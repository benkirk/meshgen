#include "shell.h"

#include "columns.h"
#include "field.h"
#include "spacing.h"

#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::Real;

namespace
{

constexpr Real pi = 3.14159265358979323846;

/// Where the wall's normals first meet the surface around it: arc lengths there, and the distances
struct Rays
{
  std::vector<Real> far, gap;
};

Rays shoot(const Outline & body, const Outline & around, const std::vector<Real> & feet)
{
  const int n = 4000;
  const Real all = around.length();
  std::vector<Complex> p;
  for (int k = 0; k <= n; ++k)
    p.push_back(around.at(k == n && around.kind() != Outline::Kind::closed ? all : all * k / n));
  Rays rays;
  for (const Real foot : feet)
    {
      if (around.kind() == Outline::Kind::half && (foot == 0 || foot == body.length())) // along the line of symmetry
        {
          rays.far.push_back(foot == 0 ? 0 : all);
          rays.gap.push_back(std::abs(around.at(rays.far.back()) - body.at(foot)));
          continue;
        }
      const Complex from = body.at(foot);
      Complex way = body.outward(foot);
      for (const auto & c : body.corners()) // at a corner neither side's normal, but the line between them
        if (std::abs(c.at - foot) < 1e-12 * body.length())
          way = c.downstream * std::polar(Real(1), c.angle / 2);
      Real least = std::numeric_limits<Real>::infinity(), s = 0;
      Real before = cross(way, p[0] - from);
      for (int k = 0; k < n; ++k)
        {
          const Real after = cross(way, p[k + 1] - from);
          if ((before <= 0) != (after <= 0) || before == 0 || after == 0)
            {
              const Real part = before == after ? 0 : before / (before - after),
                         away = dot(way, p[k] + (p[k + 1] - p[k]) * part - from);
              if (away > 0 && away < least)
                least = away, s = all * (k + part) / n;
            }
          before = after;
        }
      if (std::isinf(least))
        throw std::invalid_argument("the surface around the body is not all around it");
      for (int turn = 0; turn < 20; ++turn)
        {
          const Real by = cross(way, around.at(s) - from) / cross(way, around.along(s));
          if (!(std::abs(by) < all / n * 2))
            break; // a joint, or a surface seen edge on: the straight pieces' answer stands
          s -= by;
          if (std::abs(by) < 1e-15 * all)
            break;
        }
      if (around.kind() != Outline::Kind::closed)
        s = std::clamp(s, Real(0), all);
      rays.far.push_back(s);
      rays.gap.push_back(least);
    }
  return rays;
}

/// How much a smooth piece of the wall bends, evened out over `reach` to each side: the curvature of a curve through points has
/// kinks, and the field's columns are not to have them. Beyond its ends the piece goes on as its mirror image.
Cubic<Real> bending(const Outline & body, Real from, Real length, Real reach)
{
  const int n = 1000, m = std::min(n, std::max(1, int(std::ceil(reach / length * n))));
  std::vector<Real> raw, at, bend;
  for (int k = 0; k < n; ++k)
    raw.push_back(std::abs(body.curvature(from + length * (k + 0.5) / n)));
  const bool ring = body.kind() == Outline::Kind::closed && length > body.length() * (1 - 1e-12);
  const auto sample = [&](int k) {
    if (ring)
      return raw[((k % n) + n) % n];
    return raw[k < 0 ? -k - 1 : k >= n ? 2 * n - 1 - k : k];
  };
  for (int k = -3; k < n + 3; ++k)
    {
      Real sum = 0, all = 0;
      for (int a = -m; a <= m; ++a)
        {
          const Real u = Real(a) / (m + 1), w = std::pow(1 - u * u, 4);
          const int j = k + a;
          sum += w * sample(ring ? j : std::clamp(j, -n, 2 * n - 1)), all += w;
        }
      at.push_back(length * (k + 0.5) / n), bend.push_back(sum / all);
    }
  return spline(std::move(at), std::move(bend));
}

/// A short stretch of the wall: its middle, how sharply it bends there, and by how much over the whole of it
struct Bend
{
  Real at, curvature, turn;
};

/// The wall in stretches, its corners left out: 400 to a piece, and shorter ones where it turns by more than a tenth within one
std::vector<Bend> bends(const Outline & body)
{
  std::vector<Bend> all;
  Real start = 0;
  for (const auto & p : body.pieces())
    {
      const std::function<void(Real, Real, int)> split = [&](Real from, Real to, int depth) {
        const Real middle = (from + to) / 2, bend = std::abs(p->curvature(middle)),
                   most = std::max({bend, std::abs(p->curvature(from)), std::abs(p->curvature(to))});
        if (depth < 40 && most * (to - from) > 0.1)
          split(from, middle, depth + 1), split(middle, to, depth + 1);
        else
          all.push_back({start + middle, bend, bend * (to - from)});
      };
      for (int k = 0; k < 400; ++k)
        split(p->length() * k / 400, p->length() * (k + 1) / 400, 0);
      start += p->length();
    }
  return all;
}

/// How far apart two places on the body are, along it
Real apart(const Outline & body, Real a, Real b)
{
  return std::abs(body.kind() == Outline::Kind::closed ? std::remainder(a - b, body.length()) : a - b);
}

/// The length over which the pairing may be smoothed at a place: twice the wall's radius, and more with the distance from where it is
/// that small. Straight columns from a nose far smaller than the gap would otherwise be drawn across the body.
class Reach
{
public:
  explicit Reach(const Outline & b) : body(b)
  {
    for (const auto & b : bends(body))
      if (b.curvature * body.length() > 1)
        tight.push_back(b);
  }
  Real operator()(Real foot) const
  {
    Real least = std::numeric_limits<Real>::infinity();
    for (const auto & b : tight)
      least = std::min(least, 2 / b.curvature + apart(body, foot, b.at) / 2);
    return least;
  }

private:
  const Outline & body;
  std::vector<Bend> tight;
};

/// Spacings along the wall for places where it bends far more sharply than the evened-out law for the columns knows.
struct Fine
{
  Real at, size, band;
};

} // namespace

Pairing::Pairing(const Outline & body, const Outline & around)
  : length(body.length()), turn(around.length()), closed(body.kind() == Outline::Kind::closed)
{
  if (body.kind() != around.kind() || body.kind() == Outline::Kind::open)
    throw std::invalid_argument("a body and the surface around it are both closed, or both half of one");
  // 4000 even stretches of the body, and shorter ones about a small nose: 40 or more to the length the wall's radius sets
  const int even = 4000;
  const Reach reach_at(body);
  std::vector<Real> feet;
  const std::function<void(Real, Real)> add = [&](Real from, Real to) {
    if (const Real middle = (from + to) / 2; to - from > reach_at(middle) / 40)
      add(from, middle), add(middle, to);
    else
      feet.push_back(from);
  };
  for (int k = 0; k < even; ++k)
    add(length * k / even, length * (k + 1) / even);
  if (!closed)
    feet.push_back(length);
  auto [s, gap] = shoot(body, around, feet);
  const int points = feet.size(), n = closed ? points : points - 1; // stretches
  if (closed)
    {
      for (int k = 1; k < n; ++k)
        s[k] -= turn * std::round((s[k] - s[k - 1]) / turn);
      if (std::abs(s[n - 1] - s[0] - turn) > turn / 2)
        throw std::invalid_argument("the surface around the body does not go once around it, clockwise");
    }
  else
    s.front() = 0, s.back() = turn;
  // one period more at each end, or the mirror image: what follows has no ends to mind
  std::vector<Real> x, y;
  for (int k = -n; k <= 2 * n; ++k)
    if (closed)
      {
        const int r = ((k % n) + n) % n;
        x.push_back(feet[r] + length * ((k - r) / n)), y.push_back(s[r] + turn * ((k - r) / n));
      }
    else if (k < 0)
      x.push_back(-feet[-k]), y.push_back(-s[-k]);
    else if (k > n)
      x.push_back(2 * length - feet[2 * n - k]), y.push_back(2 * turn - s[2 * n - k]);
    else
      x.push_back(feet[k]), y.push_back(s[k]);
  if (!body.joints().empty() || !around.joints().empty() || !body.corners().empty())
    {
      // steadily forward: halfway between the largest so far and the least to come
      auto up = y, down = y;
      for (std::size_t k = 1; k < y.size(); ++k)
        up[k] = std::max(up[k], up[k - 1]);
      for (std::size_t k = y.size() - 1; k-- > 0;)
        down[k] = std::min(down[k], down[k + 1]);
      const Real reach = std::min(*std::min_element(gap.begin(), gap.end()), length / 4);
      const int wide = std::max(2, int(std::ceil(reach / length * even)));
      for (std::size_t k = 0; k < y.size(); ++k)
        {
          // the mean over a reach that changes by less than its own distance, so that it still goes forward
          Real far = (wide + 1) * length / even;
          int m = wide;
          const Real foot = closed ? x[k] - length * std::floor(x[k] / length) : x[k] < 0 ? -x[k] : x[k] > length ? 2 * length - x[k] : x[k];
          if (const Real near = reach_at(foot); near < far)
            far = near, m = std::max(wide, 40);
          std::size_t at = std::upper_bound(x.begin(), x.end(), x[k] - far) - x.begin();
          Real v = 0, sum = 0;
          for (int a = -m; a <= m; ++a)
            {
              const Real u = Real(a) / (m + 1), weight = std::pow(1 - u * u, 4), place = std::clamp(x[k] + far * u, x.front(), x.back());
              while (at + 1 < x.size() && x[at] < place)
                ++at;
              at = std::max<std::size_t>(at, 1);
              const Real part = std::clamp((place - x[at - 1]) / (x[at] - x[at - 1]), Real(0), Real(1)), low = up[at - 1] + down[at - 1],
                         high = up[at] + down[at];
              v += weight * (low + (high - low) * part) / 2, sum += weight;
            }
          y[k] = v / sum;
        }
    }
  // keep a margin beyond each end, enough for the spline to have forgotten where it stops
  const int keep = 40, low = n - keep, high = 2 * n + keep;
  far = spline(std::vector<Real>(x.begin() + low, x.begin() + high + 1), std::vector<Real>(y.begin() + low, y.begin() + high + 1));
}

Real Pairing::operator()(Real foot) const
{
  const Real rounds = closed ? std::floor(foot / length) : 0;
  return far(foot - rounds * length) + rounds * turn;
}

Real Pairing::slope(Real foot) const { return far.slope(closed ? foot - length * std::floor(foot / length) : foot); }

Shell::Shell(const libMesh::Parallel::Communicator & comm, const Outline & b, const Outline & a, const FieldSize & size)
  : body(b), around(a), pairing(b, a), rows(size.up + 1), seed(size.seed)
{
  if (size.across < 8 || size.up < 8 || size.up % 2 || !(size.first > 0) || !(size.first * size.up < 1) || !(size.corner > 0) ||
      !(size.corner <= 1) || !(size.growth > 1))
    throw std::invalid_argument("the field's mesh: 8 spacings or more each way, an even number up, a first height above 0 and "
                                "smaller than were all alike, a corner's spacing from 0 to 1, a growth above 1");
  const bool closed = body.kind() == Outline::Kind::closed;
  const Real all = body.length(), wide = all / size.across;

  // the columns: from joint to joint, with whole cells between, finer toward the corners
  std::vector<Real> ends;
  for (const auto & j : body.joints())
    ends.push_back(j.at);
  const bool smooth = closed && ends.empty();
  if (!closed || smooth)
    ends.insert(ends.begin(), 0);
  else if (ends.front() != 0) // where the outline happens to begin is no joint: the first stretch goes over it
    ends.insert(ends.begin(), ends.back() - all), ends.pop_back();
  origin = ends.front();
  ends.push_back(origin + all);
  const auto sharp = [&](Real at) {
    return std::any_of(body.corners().begin(), body.corners().end(), [&](const auto & c) {
      return std::abs(c.at - at) < 1e-12 * all || (closed && std::abs(std::remainder(c.at - at, all)) < 1e-12 * all);
    });
  };
  Real turning = 0; // of the wall, its corners left out
  const auto stretches = bends(body);
  for (const auto & b : stretches)
    turning += b.turn;
  const auto law = [&](Real bend) { return 1 / (size.across / 2. * (1 / all + (turning > 0 ? bend / turning : 1 / all))); };
  std::vector<Fine> fine; // the tightest places first, each with what bends about as sharply next to it
  {
    std::vector<Bend> left;
    for (const auto & b : stretches)
      if (law(b.curvature) < law(0) / 8)
        left.push_back(b);
    while (!left.empty())
      {
        std::size_t low = std::max_element(left.begin(), left.end(), [](const Bend & a, const Bend & b) { return a.curvature < b.curvature; }) -
                          left.begin(),
                    high = low;
        const Real least = law(left[low].curvature), much = 1.2 * least;
        while (low > 0 && law(left[low - 1].curvature) < much && left[low].at - left[low - 1].at < 4 * much)
          --low;
        while (high + 1 < left.size() && law(left[high + 1].curvature) < much && left[high + 1].at - left[high].at < 4 * much)
          ++high;
        fine.push_back({(left[low].at + left[high].at) / 2, least, (left[high].at - left[low].at) / 2});
        const auto & f = fine.back();
        left.erase(std::remove_if(left.begin(), left.end(), [&](const Bend & b) {
                     return law(b.curvature) > 0.7 * (f.size + std::log(size.growth) * std::max(apart(body, b.at, f.at) - f.band, Real(0)));
                   }), left.end());
      }
  }
  for (std::size_t k = 0; k + 1 < ends.size(); ++k)
    {
      const Real from = ends[k], piece = ends[k + 1] - from;
      Sizes sizes(piece, size.growth);
      const auto bend = bending(body, from, piece, 4 * wide);
      const auto cap = [&](Real s) { return law(bend(s)); };
      sizes.cap(cap);
      for (const auto & f : fine)
        for (const int turn : {-1, 0, 1}) // of a closed body, or not at all
          if (const Real at = f.at - from + turn * all; turn == 0 || closed)
            {
              const Real near = std::clamp(at, Real(0), piece), away = std::max(std::abs(at - near) - f.band, Real(0));
              if (f.size + std::log(size.growth) * away < cap(near) / 4)
                sizes.want(at, f.size, f.band);
            }
      if (sharp(from))
        sizes.want(0, wide * size.corner);
      if (sharp(ends[k + 1]))
        sizes.want(piece, wide * size.corner);
      const Real count = sizes.count();
      const int cells = std::max(4, int(std::ceil(count / 2 - 1e-9)));
      if (!(k == 0 && (!closed || smooth)))
        breaks.push_back(feet.size());
      for (int c = 0; c < 2 * cells; ++c)
        feet.push_back(from + sizes.place(count * c / (2 * cells)));
    }
  if (!closed)
    feet.push_back(all);
  columns = feet.size();

  // a layer's height is a geometric series: the rate that gives the first
  Real low = 0, high = 1;
  const auto first = [&](Real r) { return std::expm1(r) / std::expm1(r * (rows - 1)); };
  while (first(high) > size.first)
    high *= 2;
  for (int k = 0; k < 100; ++k)
    (first((low + high) / 2) > size.first ? low : high) = (low + high) / 2;
  rate = (low + high) / 2;

  if (!closed && sharp(0))
    breaks.insert(breaks.begin(), 0);
  if (!closed && sharp(all))
    breaks.push_back(columns - 1);

  // what is not to be crossed by a difference; the interpolation keeps to one side of a sharp end too
  std::vector<unsigned int> inner;
  for (const auto b : breaks)
    if (closed || (b > 0 && b + 1 < unsigned(columns)))
      inner.push_back(b);
  libMesh::ReplicatedMesh mesh(comm);
  mesh.allow_renumbering(false);
  mesh.set_mesh_dimension(2);
  mesh.set_spatial_dimension(2);
  const Columns numbers{unsigned(columns), unsigned(rows), closed};
  for (int j = 0; j < rows; ++j)
    for (int i = 0; i < columns; ++i)
      {
        Here h;
        straight(feet[i], j, h);
        mesh.add_point(libMesh::Point(h.at.real(), h.at.imag()), numbers.node(i, j));
      }
  connect(mesh, numbers, libMesh::QUAD9);
  phi = solve_field(mesh);

  // a half whose end is a corner is not smooth across the line of symmetry
  const auto end = [&](Real at) { return closed || sharp(at) ? Beyond::nothing : Beyond::mirrored; };
  const auto gradient = nodal_gradient(mesh, numbers, phi, end(0), end(all), inner);
  turned.resize(phi.size());
  pull.clear();
  for (int j = 0; j < rows; ++j)
    for (int i = 0; i < columns; ++i)
      {
        const auto n = numbers.node(i, j);
        Here h;
        straight(feet[i], j, h);
        const bool axis = !closed && (i == 0 || i == columns - 1);
        turned[n] = axis ? 0 : std::arg(Complex(gradient[n](0), gradient[n](1)) / h.rise);
        if (j == 0)
          pull.push_back(gradient[n].norm());
      }
  // The conjugate function on the wall, from the strength; within a corner's reach, from the corner's own field
  flux.assign(1, 0);
  for (int i = 0; i < columns - (closed ? 0 : 1); ++i)
    flux.push_back(flux.back() + charge(feet[i], i + 1 < columns ? feet[i + 1] : origin + all));
}

std::pair<Real, Real> Shell::wrap(Real foot) const
{
  const Real all = body.length(), turns = body.kind() == Outline::Kind::closed ? std::floor((foot - origin) / all) : 0;
  return {foot - turns * all, turns};
}

void Shell::straight(Real foot, Real up, Here & h) const
{
  const Real far = pairing(foot), f = height(up);
  const Complex low = body.at(foot), high = around.at(far);
  h.at = f == 0 ? low : f == 1 ? high : low + (high - low) * f;
  h.across = body.along(foot) * (1 - f) + around.along(far) * (pairing.slope(foot) * f);
  h.rise = (high - low) * (rate * std::exp(rate * up) / std::expm1(rate * (rows - 1)));
}

/// Four columns about a foot, none across a break
Shell::Stencil Shell::stencil(Real foot) const
{
  const bool closed = body.kind() == Outline::Kind::closed;
  const Real all = body.length();
  foot = wrap(foot).first;
  const int cell = std::clamp<int>(std::upper_bound(feet.begin(), feet.end(), foot) - feet.begin() - 1, 0,
                                   closed ? columns - 1 : columns - 2);
  int low = closed ? -columns : -3, high = closed ? 2 * columns : columns + 2;
  for (const int b : breaks)
    for (const int k : {b - columns, b, b + columns})
      if (k == b || closed)
        {
          if (k <= cell)
            low = std::max(low, k);
          else
            high = std::min(high, k);
        }
  const int start = std::clamp(cell - 1, low, high - 3);
  Stencil s;
  std::array<Real, 4> x;
  for (int a = 0; a < 4; ++a)
    {
      const int k = start + a;
      s.sign[a] = 1;
      if (closed)
        s.node[a] = ((k % columns) + columns) % columns, x[a] = feet[s.node[a]] + all * ((k - s.node[a]) / columns);
      else if (k < 0)
        s.node[a] = -k, x[a] = -feet[-k], s.sign[a] = -1;
      else if (k >= columns)
        s.node[a] = 2 * (columns - 1) - k, x[a] = 2 * all - feet[s.node[a]], s.sign[a] = -1;
      else
        s.node[a] = k, x[a] = feet[k];
    }
  for (int a = 0; a < 4; ++a)
    {
      Real v = 1, d = 0;
      for (int b = 0; b < 4; ++b)
        if (b != a)
          {
            d = (d * (foot - x[b]) + v) / (x[a] - x[b]);
            v *= (foot - x[b]) / (x[a] - x[b]);
          }
      s.weight[a] = v, s.slope[a] = d;
    }
  return s;
}

Chart::Here Shell::here(Real foot, Real up) const
{
  Here h;
  straight(foot, up, h);
  const auto across = stencil(foot);
  const int layer = std::clamp(int(up), 0, rows - 2), start = std::clamp(layer - 1, 0, rows - 4);
  Real angle = 0;
  for (int b = 0; b < 4; ++b)
    {
      Real w = 1;
      for (int c = 0; c < 4; ++c)
        if (c != b)
          w *= (up - start - c) / (b - c);
      const std::size_t row = std::size_t(columns) * (start + b);
      for (int a = 0; a < 4; ++a)
        {
          angle += w * across.weight[a] * across.sign[a] * turned[row + across.node[a]];
          h.phi += w * across.weight[a] * phi[row + across.node[a]];
        }
    }
  h.along = h.rise / std::abs(h.rise) * std::polar(Real(1), angle);
  return h;
}

Real Shell::strength(Real foot) const
{
  const auto s = stencil(foot);
  Real v = 0;
  for (int a = 0; a < 4; ++a)
    v += s.weight[a] * pull[s.node[a]];
  return v;
}

Real Shell::strength_slope(Real foot) const
{
  const auto s = stencil(foot);
  Real v = 0;
  for (int a = 0; a < 4; ++a)
    v += s.slope[a] * pull[s.node[a]];
  return v;
}

/// The strength's integral over a piece of wall between two of the field's nodes
Real Shell::charge(Real from, Real to) const
{
  const Real all = body.length(), middle = (from + to) / 2, half = (to - from) / 2;
  for (const auto & c : body.corners())
    {
      Real shift = 0;
      if (body.kind() == Outline::Kind::closed)
        shift = all * std::round((middle - c.at) / all);
      const Real a = from - shift - c.at, b = to - shift - c.at, reach = seed * spacing(c.at < all ? c.at : c.at * (1 - 1e-12)),
                 lam = pi / c.angle, way = middle - shift > c.at ? 1 : -1;
      if (std::max(std::abs(a), std::abs(b)) > reach)
        continue;
      const Real scale = strength(c.at + way * reach) / (lam * std::pow(reach, lam - 1));
      return way * scale * (std::pow(std::abs(b), lam) - std::pow(std::abs(a), lam));
    }
  const Real g = half * std::sqrt(Real(0.6));
  return half / 9 * (5 * strength(middle - g) + 8 * strength(middle) + 5 * strength(middle + g));
}

Real Shell::conjugate(Real foot) const
{
  Real rounds;
  std::tie(foot, rounds) = wrap(foot);
  const std::size_t k = std::clamp<std::size_t>(std::upper_bound(feet.begin(), feet.end(), foot) - feet.begin(), 1, feet.size()) - 1;
  return rounds * flux.back() + flux[k] + (foot > feet[k] ? charge(feet[k], foot) : 0);
}

Real Shell::spacing(Real foot) const
{
  foot = wrap(foot).first;
  const std::size_t k = std::clamp<std::size_t>(std::upper_bound(feet.begin(), feet.end(), foot) - feet.begin(), 1, feet.size());
  return (k == feet.size() ? origin + body.length() : feet[k]) - feet[k - 1];
}

std::array<Real, 2> Shell::find(Complex point, Real foot) const
{
  // The columns are straight and do not cross: which side of a column the point is on tells which way its own lies. That holds
  // where columns bend at a corner, too.
  const auto side = [&](Real f) {
    const Complex low = body.at(f), way = around.at(pairing(f)) - low;
    return cross(way, point - low) / std::abs(way); // below 0 when the point is further along the wall
  };
  const bool closed = body.kind() == Outline::Kind::closed;
  const Real least = closed ? foot - body.length() / 2 : 0, most = closed ? foot + body.length() / 2 : body.length();
  foot = std::clamp(foot, least, most);
  Real a = foot, fa = side(a), b = a, fb = fa;
  const Real way = fa < 0 ? 1 : -1;
  for (Real step = spacing(foot) / 4; fa != 0 && fa * fb > 0; step *= 2)
    {
      if (b == (way > 0 ? most : least))
        {
          // round-off beside the line of symmetry
          if (std::abs(fb) < 1e-13 * (std::abs(point) + body.length()))
            {
              a = b, fa = fb = 0;
              break;
            }
          throw std::runtime_error("a point near the wall was not found in the field's mesh");
        }
      a = b, fa = fb;
      b = std::clamp(b + way * step, least, most), fb = side(b);
    }
  if (fa == 0)
    b = a, fb = fa;
  for (int turn = 0; turn < 200 && fb != 0 && std::abs(b - a) > 1e-16 * (std::abs(a) + std::abs(b)); ++turn)
    {
      // the false position, and halving where that is slow
      const Real c = turn % 3 == 2 ? (a + b) / 2 : a + (b - a) * (fa / (fa - fb)), fc = side(c);
      if (c == a || c == b || fc == 0)
        {
          if (fc == 0 || std::abs(fc) <= std::min(std::abs(fa), std::abs(fb)))
            b = c, fb = fc;
          else if (std::abs(fa) < std::abs(fb))
            b = a;
          break;
        }
      ((fc < 0) == (fa < 0) ? a : b) = c;
      ((fc < 0) == (fa < 0) ? fa : fb) = fc;
    }
  foot = std::abs(fa) < std::abs(fb) ? a : b;
  const Complex low = body.at(foot), column = around.at(pairing(foot)) - low;
  const Real part = std::clamp(dot(column, point - low) / std::norm(column), Real(0), Real(1));
  return {foot, std::log1p(part * std::expm1(rate * (rows - 1))) / rate};
}

Line Shell::line(Real foot, const Tracing & how) const
{
  const bool closed = body.kind() == Outline::Kind::closed;
  const Real all = body.length();
  Line line;
  const auto go_on = [&](Complex point, bool scaled) {
    const auto at = find(point, foot);
    if (scaled)
      scale_field(line, here(at[0], at[1]).phi);
    trace(*this, at[0], at[1], line, how);
  };
  for (const auto & c : body.corners())
    {
      Real from = foot - c.at;
      if (closed)
        from -= all * std::round(from / all);
      const Real reach = seed * spacing(c.at < all ? c.at : c.at * (1 - 1e-12));
      if (std::abs(from) < 1e-12 * all)
        from = 0;
      if (std::abs(from) >= reach * 0.999)
        continue;
      const Complex to = leave_corner(body, c, from, reach, line);
      go_on(to, true);
      return line;
    }
  if (!closed && (foot == 0 || foot == all)) // the line of symmetry
    {
      trace(*this, foot, 0, line, how);
      return line;
    }
  // up to a hundredth of the field's own spacing by the wall's expansion, then on
  const Real height = std::min(0.01 * spacing(foot), 0.001 * std::abs(around.at(pairing(foot)) - body.at(foot)));
  const Complex to = leave_wall(body, foot, strength(foot), strength_slope(foot), height, line);
  go_on(to, false);
  return line;
}

} // namespace meshgen
