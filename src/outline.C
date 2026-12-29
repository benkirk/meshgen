#include "outline.h"

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::Real;

namespace
{

constexpr Real pi = 3.14159265358979323846;
constexpr Complex I(0, 1);

Complex unit(Complex a) { return a / std::abs(a); }

/// an angle from 0 to a whole turn
Real positive(Real a) { return a < 0 ? a + 2 * pi : a; }

class Line : public Piece
{
public:
  Line(Complex a, Complex b) : from(a), to(b), way(unit(b - a)), size(std::abs(b - a))
  {
    if (!(size > 0))
      throw std::invalid_argument("a line between two points at one place");
  }
  Real length() const override { return size; }
  Complex at(Real s) const override { return s <= size / 2 ? from + way * s : to + way * (s - size); }
  Complex along(Real) const override { return way; }
  Real curvature(Real) const override { return 0; }
  Real bend(Real) const override { return 0; }
  PiecePtr offset(Real d) const override { return line(from + I * way * d, to + I * way * d); }
  PiecePtr cut(Real a, Real b) const override { return line(at(a), at(b)); }
  Real nearest(Complex z) const override { return std::clamp(dot(way, z - from), Real(0), size); }

private:
  Complex from, to, way;
  Real size;
};

class Arc : public Piece
{
public:
  Arc(Complex c, Complex f, Real t) : centre(c), from(f), turn(t), radius(std::abs(f - c))
  {
    if (!(radius > 0) || !(std::abs(turn) > 0) || !(std::abs(turn) <= 2 * pi * (1 + 1e-12)))
      throw std::invalid_argument("an arc needs a radius, and a turn of at most a whole circle");
  }
  Real length() const override { return radius * std::abs(turn); }
  Complex at(Real s) const override { return centre + spoke(s); }
  Complex along(Real s) const override { return unit(spoke(s)) * Complex(0, turn > 0 ? 1 : -1); }
  Real curvature(Real) const override { return (turn > 0 ? 1 : -1) / radius; }
  Real bend(Real) const override { return 0; }
  PiecePtr offset(Real d) const override
  {
    const Real r = turn > 0 ? radius - d : radius + d;
    if (!(r > 0))
      throw std::invalid_argument("the curve at a distance of " + std::to_string(d) + " would fold");
    return arc(centre, centre + (from - centre) * (r / radius), turn);
  }
  PiecePtr cut(Real a, Real b) const override { return arc(centre, at(a), turn * (b - a) / length()); }
  Real nearest(Complex z) const override
  {
    if (z == centre)
      return 0;
    // from the arc's middle, so that beyond an end the nearer end is taken
    const Real middle = std::arg((z - centre) / spoke(length() / 2)) * (turn > 0 ? 1 : -1);
    return std::clamp(length() / 2 + middle * radius, Real(0), length());
  }

private:
  Complex spoke(Real s) const { return (from - centre) * std::polar(Real(1), s * (turn > 0 ? 1 : -1) / radius); }

  Complex centre, from;
  Real turn, radius;
};

/// A piece's mirror image about x = `plane`, run the other way so that the body stays on its right
class Mirrored : public Piece
{
public:
  Mirrored(PiecePtr p, Real x) : of(std::move(p)), plane(x) {}
  Real length() const override { return of->length(); }
  Complex at(Real s) const override { return flip(of->at(length() - s)); }
  Complex along(Real s) const override { return std::conj(of->along(length() - s)); }
  Real curvature(Real s) const override { return of->curvature(length() - s); }
  Real bend(Real s) const override { return -of->bend(length() - s); }
  PiecePtr offset(Real d) const override { return std::make_shared<Mirrored>(of->offset(d), plane); }
  PiecePtr cut(Real a, Real b) const override { return std::make_shared<Mirrored>(of->cut(length() - b, length() - a), plane); }
  Real nearest(Complex z) const override { return length() - of->nearest(flip(z)); }

private:
  Complex flip(Complex z) const { return {2 * plane - z.real(), z.imag()}; }

  PiecePtr of;
  Real plane;
};

/// A spline p(u), or the curve at a distance to its left, for u from `low` to `high`
class Curve : public Piece
{
public:
  Curve(std::shared_ptr<const Cubic<Complex>> spline, Real d, Real u0, Real u1)
    : p(std::move(spline)), distance(d), low(u0), high(u1)
  {
    std::vector<Real> knots{low};
    for (const Real u : p->places())
      if (u > low + 1e-12 * (high - low) && u < high - 1e-12 * (high - low))
        knots.push_back(u);
    knots.push_back(high);
    std::vector<Real> s, u, slope;
    Real sum = 0;
    const auto keep = [&](Real at) {
      if (!(speed(at) > 0))
        throw std::invalid_argument("the curve at a distance of " + std::to_string(distance) + " would fold");
      s.push_back(sum), u.push_back(at), slope.push_back(1 / speed(at));
    };
    keep(low);
    for (std::size_t k = 0; k + 1 < knots.size(); ++k)
      for (int part = 0; part < 8; ++part)
        {
          const Real h = (knots[k + 1] - knots[k]) / 8, a = knots[k] + part * h, m = a + h / 2,
                     g = h / 2 * std::sqrt(Real(0.6));
          sum += h / 18 * (5 * speed(m - g) + 8 * speed(m) + 5 * speed(m + g));
          keep(part == 7 ? knots[k + 1] : a + h);
        }
    place = Cubic<Real>(std::move(s), std::move(u), std::move(slope));
    for (const Real at : place.values())
      kept.push_back(point(at));
  }
  Real length() const override { return place.places().back(); }
  Complex at(Real s) const override { return point(place(s)); }
  Complex along(Real s) const override { return unit(p->slope(place(s))); }
  Real curvature(Real s) const override
  {
    const Real k = bare(place(s));
    return k / (1 - k * distance);
  }
  Real bend(Real s) const override
  {
    const Real u = place(s), k = bare(u);
    const Complex a = p->slope(u), b = p->second(u);
    const Real size = std::abs(a),
               change = (cross(a, p->third(u)) / (size * size * size) - 3 * k * dot(a, b) / (size * size)) / size,
               shrink = 1 - k * distance;
    return change / (shrink * shrink * shrink);
  }
  PiecePtr offset(Real d) const override { return std::make_shared<Curve>(p, distance + d, low, high); }
  PiecePtr cut(Real a, Real b) const override { return std::make_shared<Curve>(p, distance, place(a), place(b)); }
  Real nearest(Complex z) const override
  {
    const std::size_t n = place.places().size();
    std::size_t best = 0;
    for (std::size_t k = 1; k < n; ++k)
      if (std::norm(kept[k] - z) < std::norm(kept[best] - z))
        best = k;
    // the distance's slope changes sign between the neighbours
    const auto refine = [&](std::size_t k) {
      Real a = place.places()[k ? k - 1 : 0], b = place.places()[std::min(k + 1, n - 1)];
      for (int turn = 0; turn < 100 && b - a > 1e-15 * length(); ++turn)
        {
          const Real m = (a + b) / 2;
          (dot(along(m), z - at(m)) > 0 ? a : b) = m;
        }
      return (a + b) / 2;
    };
    const Real s = refine(best);
    if (best > 0 && best + 1 < n)
      return s;
    // a closed curve's two ends are one point: the nearest may be off either
    const Real t = refine(best ? 0 : n - 1);
    return std::abs(at(t) - z) < std::abs(at(s) - z) ? t : s;
  }

private:
  Real bare(Real u) const
  {
    const Complex a = p->slope(u);
    const Real size = std::abs(a);
    return cross(a, p->second(u)) / (size * size * size);
  }
  Real speed(Real u) const { return std::abs(p->slope(u)) * (1 - bare(u) * distance); }
  Complex point(Real u) const { return (*p)(u) + I * unit(p->slope(u)) * distance; }

  std::shared_ptr<const Cubic<Complex>> p;
  Real distance, low, high;
  Cubic<Real> place; ///< u at an arc length
  std::vector<Complex> kept; ///< the points at its places, for nearest() to look through
};

/// The spline by the chords' running length, through points[skip] to points[last]; the others only guide its ends
PiecePtr through(const std::vector<Complex> & points, std::size_t skip, std::size_t last)
{
  std::vector<Real> u{0};
  for (std::size_t k = 1; k < points.size(); ++k)
    u.push_back(u.back() + std::abs(points[k] - points[k - 1]));
  const Real low = u[skip], high = u[last];
  return std::make_shared<Curve>(std::make_shared<Cubic<Complex>>(spline(std::move(u), points)), 0, low, high);
}

/// Where the end of one piece crosses the start of the next: the arc lengths on each
std::pair<Real, Real> crossing(const Piece & a, const Piece & b)
{
  constexpr int n = 400;
  std::vector<Complex> pa, pb;
  for (int k = 0; k <= n; ++k)
    pa.push_back(a.at(a.length() * k / n)), pb.push_back(b.at(b.length() * k / n));
  for (int i = n; i-- > 0;)
    for (int j = 0; j < n; ++j)
      {
        const Complex da = pa[i + 1] - pa[i], db = pb[j + 1] - pb[j], gap = pb[j] - pa[i];
        const Real det = cross(da, db);
        if (det == 0)
          continue;
        const Real x = cross(gap, db) / det, y = cross(gap, da) / det;
        if (x < 0 || x > 1 || y < 0 || y > 1)
          continue;
        Real s = a.length() * (i + x) / n, t = b.length() * (j + y) / n;
        for (int turn = 0; turn < 50; ++turn)
          {
            const Complex miss = b.at(t) - a.at(s), ta = a.along(s), tb = b.along(t);
            const Real d = cross(ta, tb);
            s += cross(miss, tb) / d, t += cross(miss, ta) / d;
          }
        return {s, t};
      }
  throw std::invalid_argument("the curve at that distance does not close at a corner: the distance is too large there");
}

} // namespace

PiecePtr line(Complex from, Complex to) { return std::make_shared<Line>(from, to); }

PiecePtr arc(Complex centre, Complex from, Real turn) { return std::make_shared<Arc>(centre, from, turn); }

PiecePtr curve(const std::vector<Complex> & points, bool first_mirrored, bool last_mirrored)
{
  if (points.size() < 4)
    throw std::invalid_argument("a curve needs four points or more");
  const std::size_t more = std::min<std::size_t>(points.size() - 1, 12);
  std::vector<Complex> all;
  if (first_mirrored)
    for (std::size_t k = more; k > 0; --k)
      all.push_back(std::conj(points[k]));
  const std::size_t skip = all.size();
  all.insert(all.end(), points.begin(), points.end());
  if (last_mirrored)
    for (std::size_t k = 1; k <= more; ++k)
      all.push_back(std::conj(points[points.size() - 1 - k]));
  return through(all, skip, skip + points.size() - 1);
}

PiecePtr closed_curve(const std::vector<Complex> & points)
{
  const std::size_t n = points.size(), more = std::min<std::size_t>(n, 12);
  if (n < 4)
    throw std::invalid_argument("a curve needs four points or more");
  std::vector<Complex> all(points.end() - more, points.end());
  all.insert(all.end(), points.begin(), points.end());
  all.insert(all.end(), points.begin(), points.begin() + more);
  return through(all, more, more + n);
}

Outline::Outline(std::vector<PiecePtr> pieces) : parts(std::move(pieces))
{
  if (parts.empty())
    throw std::invalid_argument("an outline of no pieces");
  starts.push_back(0);
  for (const auto & p : parts)
    starts.push_back(starts.back() + p->length());
  const Real near = 1e-9 * length();
  const auto end = [&](std::size_t k) { return parts[k]->at(parts[k]->length()); };
  for (std::size_t k = 0; k + 1 < parts.size(); ++k)
    if (std::abs(parts[k + 1]->at(0) - end(k)) > near)
      throw std::invalid_argument("piece " + std::to_string(k + 1) + " of an outline does not end where the next begins");
  const Complex a = parts.front()->at(0), b = end(parts.size() - 1);
  if (std::abs(a - b) <= near)
    what = Kind::closed;
  else if (std::abs(a.imag()) <= near && std::abs(b.imag()) <= near)
    what = Kind::half;
  Real area = 0; // twice it, positive if counter-clockwise; a half is closed along y = 0
  for (const auto & p : parts)
    for (int k = 0; k < 64; ++k)
      area += cross(p->at(p->length() * k / 64), p->at(p->length() * (k + 1) / 64));
  if (what != Kind::open && !(area < 0))
    throw std::invalid_argument("an outline goes clockwise about the body");

  const auto join = [&](std::size_t k, std::size_t next) {
    const Real l = parts[k]->length(), turn = std::arg(parts[next]->along(0) / parts[k]->along(l));
    const bool corner = std::abs(turn) > 1e-6;
    if (corner || std::abs(parts[next]->curvature(0) - parts[k]->curvature(l)) * length() > 1e-6)
      breaks.push_back({starts[next], corner ? turn : 0});
    if (corner)
      turns.push_back({starts[next], pi - turn, parts[next]->along(0)});
  };
  if (what == Kind::closed)
    join(parts.size() - 1, 0);
  // at an end on the line of symmetry: the angle from the wall to that line, outside the body
  const auto tip = [&](Real at, Real angle, Complex downstream) {
    if (std::abs(angle - pi / 2) > 1e-6)
      turns.push_back({at, 2 * angle, downstream});
  };
  if (what == Kind::half)
    tip(0, positive(std::arg(-1. / parts.front()->along(0))), parts.front()->along(0));
  for (std::size_t k = 0; k + 1 < parts.size(); ++k)
    join(k, k + 1);
  if (what == Kind::half)
    {
      const Complex back = -parts.back()->along(parts.back()->length());
      tip(length(), positive(std::arg(back)), std::conj(back));
    }
}

Outline::Place Outline::find(Real s, Side side) const
{
  const Real all = length(), near = 1e-13 * all;
  if (what == Kind::closed)
    {
      s -= all * std::floor(s / all);
      if (s > all - near)
        s = 0;
      if (s <= near && side == Side::before)
        return {parts.size() - 1, parts.back()->length()};
    }
  std::size_t k = std::upper_bound(starts.begin() + 1, starts.end() - 1, s + near) - starts.begin() - 1;
  if (side == Side::before && k > 0 && s - starts[k] <= near)
    --k;
  return {k, std::clamp(s - starts[k], Real(0), parts[k]->length())};
}

Complex Outline::at(Real s) const
{
  const auto p = find(s, Side::after);
  return parts[p.piece]->at(p.s);
}

Complex Outline::along(Real s, Side side) const
{
  const auto p = find(s, side);
  return parts[p.piece]->along(p.s);
}

Real Outline::curvature(Real s, Side side) const
{
  const auto p = find(s, side);
  return parts[p.piece]->curvature(p.s);
}

Real Outline::bend(Real s, Side side) const
{
  const auto p = find(s, side);
  return parts[p.piece]->bend(p.s);
}

Real Outline::nearest(Complex z) const
{
  Real best = 0, least = std::numeric_limits<Real>::infinity();
  for (std::size_t k = 0; k < parts.size(); ++k)
    {
      const Real s = parts[k]->nearest(z), d = std::abs(parts[k]->at(s) - z);
      if (d < least)
        least = d, best = starts[k] + s;
    }
  return best;
}

Real Outline::at_x(Real x, Real from, Real to) const
{
  const Real near = 1e-13 * length();
  if (!(from >= -near) || !(to <= length() + near) || !(from < to))
    throw std::invalid_argument("a place by its x is looked for between two arc lengths of the outline");
  const auto refuse = [&](const char * why) { throw std::invalid_argument("the wall is " + std::string(why) + " x = " + std::to_string(x) + " in the part asked about"); };
  std::vector<Real> found;
  const auto keep = [&](Real s) {
    if (found.empty() || s - found.back() > near) // where two stretches meet it is found in both
      found.push_back(s);
  };
  for (std::size_t k = 0; k < parts.size(); ++k)
    {
      const auto & piece = *parts[k];
      const Real low = std::max(Real(0), from - starts[k]), high = std::min(piece.length(), to - starts[k]);
      if (!(high - low > near))
        continue;
      // cut where the curve turns back in x: in each stretch between, x only grows or only falls
      constexpr int samples = 400;
      std::vector<Real> cuts{low};
      const auto way = [&](Real s) { return piece.along(s).real(); };
      const auto sample = [&](int n) { return n == samples ? high : low + (high - low) * n / samples; };
      for (int n = 0; n < samples; ++n)
        if (Real a = sample(n), b = sample(n + 1); way(a) * way(b) < 0)
          {
            const bool grows = way(a) > 0;
            for (int turn = 0; turn < 60; ++turn)
              {
                const Real m = (a + b) / 2;
                ((way(m) > 0) == grows ? a : b) = m;
              }
            cuts.push_back((a + b) / 2);
          }
      cuts.push_back(high);
      for (std::size_t c = 0; c + 1 < cuts.size(); ++c)
        {
          Real a = cuts[c], b = cuts[c + 1];
          const Real start = piece.at(a).real() - x, end = piece.at(b).real() - x;
          if (std::abs(start) <= near && std::abs(end) <= near && b - a > 1e-6 * length())
            refuse("upright at");
          if (std::abs(start) <= near)
            keep(starts[k] + a);
          else if (std::abs(end) <= near)
            keep(starts[k] + b);
          else if (start * end < 0)
            {
              // Newton's steps, from where a straight wall would have it, kept between two places on either side
              Real s = a - start * (b - a) / (end - start);
              for (int turn = 0; turn < 100; ++turn)
                {
                  const Real off = piece.at(s).real() - x;
                  if (off == 0)
                    break;
                  (off * start > 0 ? a : b) = s;
                  Real next = s - off / way(s);
                  if (!(next > a && next < b))
                    next = (a + b) / 2;
                  const bool done = std::abs(next - s) <= 1e-16 * length();
                  s = next;
                  if (done)
                    break;
                }
              keep(starts[k] + s);
            }
        }
    }
  if (what == Kind::closed && found.size() > 1 && found.front() <= near && found.back() >= length() - near)
    found.pop_back(); // its start and its end are one point
  if (found.empty())
    refuse("nowhere at");
  if (found.size() > 1)
    refuse("more than once at");
  return found[0];
}

Outline close_body(const Outline & wall, Real extension)
{
  if (wall.kind() != Outline::Kind::open)
    throw std::invalid_argument("only an open wall is closed by an extension");
  if (!(extension > 0))
    throw std::invalid_argument("an extension has a length above 0");
  auto pieces = wall.pieces();
  const Real all = wall.length();
  const Complex a = wall.at(0), b = wall.at(all), ta = wall.along(0), tb = wall.along(all, Side::before);
  Complex end = b + tb * extension;
  if (std::abs(a.imag()) <= 1e-9 * all) // back to y = 0, on a circle about a point of it that the extension touches
    {
      pieces.push_back(line(b, end));
      const Real radius = end.imag() / tb.real();
      if (!(tb.real() > 0) || !(radius > 0))
        throw std::invalid_argument("the extension of a half body must run downstream, above y = 0");
      const Complex centre = (end - I * tb * radius).real();
      pieces.push_back(arc(centre, end, -positive(std::arg(end - centre))));
      return Outline(pieces);
    }
  // a circle that both extensions touch: its centre is as far to the right of the one's end as of the other's start
  Complex start = a - ta * extension;
  const Complex apart = I * (tb - ta);
  if (!(std::abs(apart) > 1e-6))
    throw std::invalid_argument("a round cap needs a wall whose two ends do not run the same way");
  // It is there when the line from the one to the other runs along `apart`. If not, one end goes on until it does.
  if (const Real off = cross(unit(apart), end - start); std::abs(off) > 1e-9 * all)
    {
      const Real more = off / cross(unit(apart), tb);
      (more < 0 ? end : start) -= (more < 0 ? tb : ta) * more;
    }
  const Complex across = end - start;
  const Real radius = std::abs(across) / std::abs(apart);
  const Complex centre = end - I * tb * radius;
  if (!(dot(across, apart) > 0))
    throw std::invalid_argument("the wall's two ends run into each other before a round cap can join them: a shorter extension");
  pieces.push_back(line(b, end));
  pieces.push_back(arc(centre, end, -positive(std::arg((end - centre) / (start - centre)))));
  pieces.push_back(line(start, a));
  return Outline(pieces);
}

Outline mirror_body(const Outline & wall, Real extension)
{
  if (wall.kind() == Outline::Kind::closed)
    throw std::invalid_argument("a closed wall has no start to be mirrored about");
  if (!(extension > 0))
    throw std::invalid_argument("an extension has a length above 0");
  const Real all = wall.length();
  const Complex a = wall.at(0), b = wall.at(all), way = wall.along(all, Side::before), end = b + way * extension;
  if (!(way.real() > 0) || !(b.real() > a.real()))
    throw std::invalid_argument("a wall mirrored about its start must run away from it, to its last end");
  const Real radius = (end.imag() - a.imag() + extension) / (1 + way.real());
  const Complex centre = end - I * way * radius, low = centre - I * radius;
  if (!(radius > 0) || !(low.real() > a.real()))
    throw std::invalid_argument("the wall's end can not be brought back below its start by an arc: a longer extension");
  const Real turn = -positive(std::arg((end - centre) / (low - centre)));
  auto pieces = wall.pieces();
  pieces.insert(pieces.end(), {line(b, end), arc(centre, end, turn)});
  auto back = pieces;
  std::reverse(back.begin(), back.end());
  const auto flip = [&](Complex z) { return Complex(2 * a.real() - z.real(), z.imag()); };
  pieces.push_back(line(low, flip(low)));
  for (const auto & p : back)
    pieces.push_back(std::make_shared<Mirrored>(p, a.real()));
  return Outline(pieces);
}

Outline offset(const Outline & outline, Real distance)
{
  if (!(distance > 0))
    throw std::invalid_argument("the outer boundary is at a distance above 0");
  if (outline.kind() == Outline::Kind::open)
    throw std::invalid_argument("the curve at a distance is taken about a closed body");
  const bool closed = outline.kind() == Outline::Kind::closed;
  const auto & parts = outline.pieces();
  const std::size_t n = parts.size();
  std::vector<PiecePtr> moved;
  for (const auto & p : parts)
    moved.push_back(p->offset(distance));

  const auto turn_after = [&](std::size_t k) { return std::arg(parts[(k + 1) % n]->along(0) / parts[k]->along(parts[k]->length())); };
  std::vector<Real> from(n, 0), to;
  for (const auto & p : moved)
    to.push_back(p->length());
  for (std::size_t k = 0; k + (closed ? 0 : 1) < n; ++k)
    if (turn_after(k) > 1e-6)
      std::tie(to[k], from[(k + 1) % n]) = crossing(*moved[k], *moved[(k + 1) % n]);

  std::vector<PiecePtr> pieces;
  const auto fan = [&](Complex corner, Complex start, Real turn) { pieces.push_back(arc(corner, corner + start * distance, turn)); };
  if (!closed)
    {
      const Real turn = std::arg(outline.outward(0) / Complex(-1));
      if (turn < -1e-6)
        fan(outline.at(0), -1, turn);
      else if (turn > 1e-6)
        throw std::invalid_argument("a body hollow on the line of symmetry has no outer boundary by distance here");
    }
  for (std::size_t k = 0; k < n; ++k)
    {
      if (!(to[k] > from[k]))
        throw std::invalid_argument("the distance is too large: a whole piece of the outline is lost at a corner");
      const bool whole = from[k] == 0 && to[k] == moved[k]->length();
      pieces.push_back(whole ? moved[k] : moved[k]->cut(from[k], to[k]));
      if (k + 1 < n || closed)
        if (const Real turn = turn_after(k); turn < -1e-6)
          fan(parts[k]->at(parts[k]->length()), I * parts[k]->along(parts[k]->length()), turn);
    }
  if (!closed)
    {
      const Complex last = outline.outward(outline.length(), Side::before);
      if (const Real turn = std::arg(1. / last); turn < -1e-6)
        fan(outline.at(outline.length()), last, turn);
      else if (turn > 1e-6)
        throw std::invalid_argument("a body hollow on the line of symmetry has no outer boundary by distance here");
    }
  Outline out(pieces);
  for (int k = 0; k <= 2000; ++k)
    {
      const Complex z = out.at(out.length() * k / 2000);
      if (!(std::abs(outline.at(outline.nearest(z)) - z) > distance * (1 - 1e-9)))
        throw std::invalid_argument("the outer boundary by distance crosses itself: the distance is too large for this body");
    }
  return out;
}

Outline round_off(const Outline & around, Real radius)
{
  if (!(radius > 0))
    throw std::invalid_argument("a corner is rounded by a radius above 0");
  auto pieces = around.pieces();
  const bool closed = around.kind() == Outline::Kind::closed;
  std::vector<PiecePtr> out;
  std::size_t n = pieces.size();
  std::vector<PiecePtr> after(n); // the arc that follows a piece, if any
  for (std::size_t k = 0; k + (closed ? 0 : 1) < n; ++k)
    {
      const std::size_t next = (k + 1) % n;
      const auto a = pieces[k], b = pieces[next];
      const Real turn = std::arg(b->along(0) / a->along(a->length()));
      if (!(turn > 1e-6))
        continue;
      for (Real r = radius; r > 1e-3 * radius; r /= 2)
        try
          {
            const auto high = a->offset(r);
            const Complex centre = high->at(crossing(*high, *b->offset(r)).first);
            const Real s = a->nearest(centre), t = b->nearest(centre);
            // half of each piece at most: its other end may want an arc too
            if (s < a->length() / 2 || t > b->length() / 2 || std::abs(std::abs(a->at(s) - centre) - r) > 1e-9 * r ||
                std::abs(std::abs(b->at(t) - centre) - r) > 1e-9 * r)
              continue;
            after[k] = arc(centre, a->at(s), positive(std::arg((b->at(t) - centre) / (a->at(s) - centre))));
            pieces[k] = a->cut(0, s), pieces[next] = b->cut(t, b->length());
            break;
          }
        catch (const std::invalid_argument &)
          {
          }
    }
  for (std::size_t k = 0; k < n; ++k)
    {
      out.push_back(pieces[k]);
      if (after[k])
        out.push_back(after[k]);
    }
  return Outline(out);
}

} // namespace meshgen
