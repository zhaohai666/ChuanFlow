// 5.670 (BRAPSTEP): ISO 10303-21 planar-facet B-rep import -> triangulation.
#include "cf/fvm/BrepImport.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

// ------------------------------------------------------------------ STEP values
struct Val
{
    enum Kind
    {
        Num,
        Str,
        Enum,
        Ref,
        List,
        None,
        Derived
    } kind = None;
    double num = 0;
    std::string word;
    int ref = 0;
    std::vector<Val> list;

    bool isRef() const { return kind == Ref; }
    bool isList() const { return kind == List; }
    bool isNum() const { return kind == Num; }
    bool isTrue() const { return kind == Enum && word == "T"; }
};

struct Entity
{
    std::string type;
    std::vector<Val> args;
    bool present = false;
    int line = 0;
};

std::string trim(const std::string& s)
{
    std::size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r' || s[a] == '\n'))
        ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r' || s[b - 1] == '\n'))
        --b;
    return s.substr(a, b - a);
}

// Parse one STEP construct: number, string, enum, $, *, #ref, ( ... ).
class ValParser
{
public:
    ValParser(const std::string& s, std::size_t pos = 0) : s_(s), p_(pos) {}

    std::size_t pos() const { return p_; }

    void skipWs()
    {
        while (p_ < s_.size() && (s_[p_] == ' ' || s_[p_] == '\t' || s_[p_] == '\r' || s_[p_] == '\n'))
            ++p_;
    }

    bool atEnd()
    {
        skipWs();
        return p_ >= s_.size();
    }

    Val parse()
    {
        skipWs();
        if (p_ >= s_.size()) cfFatal("STEP parse: unexpected end of input");
        const char c = s_[p_];
        Val v;
        if (c == '(')
        {
            ++p_;
            v.kind = Val::List;
            skipWs();
            if (p_ < s_.size() && s_[p_] == ')')
            {
                ++p_;
                return v;
            }
            while (true)
            {
                v.list.push_back(parse());
                skipWs();
                if (p_ >= s_.size())
                    cfFatal("STEP parse: unterminated list");
                if (s_[p_] == ',')
                {
                    ++p_;
                    continue;
                }
                if (s_[p_] == ')')
                {
                    ++p_;
                    break;
                }
                cfFatal("STEP parse: expected ',' or ')' in list");
            }
            return v;
        }
        if (c == '\'')
        {
            ++p_;
            v.kind = Val::Str;
            while (p_ < s_.size())
            {
                if (s_[p_] == '\'')
                {
                    if (p_ + 1 < s_.size() && s_[p_ + 1] == '\'')
                    {
                        v.word += '\'';
                        p_ += 2;
                        continue;
                    }
                    ++p_;
                    break;
                }
                v.word += s_[p_++];
            }
            return v;
        }
        if (c == '#')
        {
            ++p_;
            v.kind = Val::Ref;
            int id = 0;
            bool any = false;
            while (p_ < s_.size() && std::isdigit(static_cast<unsigned char>(s_[p_])))
            {
                id = id * 10 + (s_[p_++] - '0');
                any = true;
            }
            if (!any) cfFatal("STEP parse: bad entity reference");
            v.ref = id;
            return v;
        }
        if (c == '$')
        {
            ++p_;
            v.kind = Val::None;
            return v;
        }
        if (c == '*')
        {
            ++p_;
            v.kind = Val::Derived;
            return v;
        }
        if (c == '.')
        {
            ++p_;
            v.kind = Val::Enum;
            while (p_ < s_.size() && s_[p_] != '.')
                v.word += s_[p_++];
            if (p_ >= s_.size()) cfFatal("STEP parse: unterminated enum");
            ++p_;
            return v;
        }
        // number (leading sign allowed)
        {
            const std::size_t start = p_;
            if (p_ < s_.size() && (s_[p_] == '+' || s_[p_] == '-')) ++p_;
            bool any = false;
            while (p_ < s_.size()
                   && (std::isdigit(static_cast<unsigned char>(s_[p_])) || s_[p_] == '.'
                       || s_[p_] == 'e' || s_[p_] == 'E'
                       || ((s_[p_] == '+' || s_[p_] == '-') && p_ > start
                           && (s_[p_ - 1] == 'e' || s_[p_ - 1] == 'E'))))
            {
                ++p_;
                any = true;
            }
            if (!any) cfFatal("STEP parse: unexpected character '" + std::string(1, c) + "'");
            v.kind = Val::Num;
            v.num = std::stod(s_.substr(start, p_ - start));
            return v;
        }
    }

private:
    const std::string& s_;
    std::size_t p_;
};

// Split a STEP DATA section into statements on ';' at depth 0 outside strings
// and comments. Comments (/* ... */) are stripped.
std::vector<std::string> splitStatements(const std::string& text)
{
    std::string clean;
    clean.reserve(text.size());
    for (std::size_t i = 0; i < text.size();)
    {
        if (i + 1 < text.size() && text[i] == '/' && text[i + 1] == '*')
        {
            const std::size_t e = text.find("*/", i + 2);
            if (e == std::string::npos) cfFatal("STEP: unterminated comment");
            clean += ' ';
            i = e + 2;
            continue;
        }
        clean += text[i++];
    }
    std::vector<std::string> out;
    std::string cur;
    int depth = 0;
    bool inStr = false;
    for (std::size_t i = 0; i < clean.size(); ++i)
    {
        const char c = clean[i];
        if (inStr)
        {
            cur += c;
            if (c == '\'')
            {
                if (i + 1 < clean.size() && clean[i + 1] == '\'')
                {
                    cur += clean[++i];
                }
                else
                {
                    inStr = false;
                }
            }
            continue;
        }
        if (c == '\'')
        {
            inStr = true;
            cur += c;
            continue;
        }
        if (c == '(') ++depth;
        if (c == ')') --depth;
        if (c == ';' && depth == 0)
        {
            const std::string st = trim(cur);
            if (!st.empty()) out.push_back(st);
            cur.clear();
            continue;
        }
        cur += c;
    }
    const std::string rest = trim(cur);
    if (!rest.empty()) out.push_back(rest);
    return out;
}

std::string upper(std::string s)
{
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

// ------------------------------------------------------------------ model
// 5.749 (BREPASM): rigid transform mapping child-local coordinates into
// parent coordinates. Identity leaves every point/direction bit-exact.
struct RigidTransform
{
    Vector o{0, 0, 0};
    Vector ex{1, 0, 0};
    Vector ey{0, 1, 0};
    Vector ez{0, 0, 1};
    bool identity = true;
    Vector point(const Vector& p) const
    {
        return identity ? p : o + ex * p.x + ey * p.y + ez * p.z;
    }
    Vector dir(const Vector& d) const
    {
        return identity ? d : ex * d.x + ey * d.y + ez * d.z;
    }
};

struct Files
{
    std::map<int, Entity> ents;
    const RigidTransform* active = nullptr;  // 5.749: current solid's placement

    const Entity& entity(int id) const
    {
        const auto it = ents.find(id);
        if (it == ents.end() || !it->second.present)
            cfFatal("STEP: reference #" + std::to_string(id) + " is not defined");
        return it->second;
    }

    const Entity& get(int id, const std::string& expect) const
    {
        const Entity& e = entity(id);
        if (e.type != expect)
            cfFatal("STEP: #" + std::to_string(id) + " is " + e.type + ", expected "
                    + expect);
        return e;
    }

    const Val& arg(const Entity& e, std::size_t i) const
    {
        if (e.args.size() <= i)
            cfFatal("STEP: " + e.type + " has too few arguments");
        return e.args[i];
    }

    int refArg(const Entity& e, std::size_t i) const
    {
        const Val& v = arg(e, i);
        if (!v.isRef()) cfFatal("STEP: " + e.type + " argument " + std::to_string(i + 1)
                                + " is not an entity reference");
        return v.ref;
    }
};

// 5.743 (NURBS): a STEP complex entity instance groups the supertype
// components of a multiple-inheritance entity:
//   #id = ( BOUNDED_CURVE() B_SPLINE_CURVE(...) B_SPLINE_CURVE_WITH_KNOTS(...)
//           CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(...)
//           REPRESENTATION_ITEM('') );
// 5.745 (NURBSURF) adds the rational B-spline *surface* shape:
//   #id = ( BOUNDED_SURFACE() B_SPLINE_SURFACE(...) B_SPLINE_SURFACE_WITH_KNOTS(...)
//           GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((...)))
//           REPRESENTATION_ITEM('') SURFACE() );
// The curve shape is synthesised into a RATIONAL_B_SPLINE_CURVE entity with
// arguments [name, degree, control_points, form, closed, self_intersect,
// multiplicities, knots, knot_spec, weights]; the surface shape into a
// RATIONAL_B_SPLINE_SURFACE entity with arguments [name, u_degree, v_degree,
// control_points_list, surface_form, u_closed, v_closed, self_intersect,
// u_multiplicities, v_multiplicities, u_knots, v_knots, knot_spec, weights].
// Every other complex instance stays refused.
Entity parseComplexEntity(const std::string& rhs, int id)
{
    auto bad = [&]() -> void
    {
        cfFatal("STEP: complex entity instance #" + std::to_string(id)
                + " is not supported");
    };
    if (rhs.empty() || rhs[0] != '(') bad();
    std::map<std::string, Val> comps;
    std::size_t pos = 1;
    auto skipWs = [&]()
    {
        while (pos < rhs.size() && std::isspace(static_cast<unsigned char>(rhs[pos]))) ++pos;
    };
    while (true)
    {
        skipWs();
        if (pos >= rhs.size()) bad();
        if (rhs[pos] == ')')
        {
            ++pos;
            break;
        }
        const std::size_t s = pos;
        while (pos < rhs.size()
               && (std::isalnum(static_cast<unsigned char>(rhs[pos])) || rhs[pos] == '_'))
            ++pos;
        const std::string name = rhs.substr(s, pos - s);
        if (name.empty()) bad();
        skipWs();
        if (pos >= rhs.size() || rhs[pos] != '(') bad();
        ValParser vp(rhs, pos);
        Val v = vp.parse();
        pos = vp.pos();
        if (v.kind != Val::List) bad();
        if (comps.count(name)) bad();
        comps[name] = std::move(v);
    }
    skipWs();
    if (pos != rhs.size()) bad();
    // Every component must belong to exactly one rational B-spline family:
    // the curve supertypes or the surface supertypes (never mixed).
    static const std::set<std::string> curveComps = {
        "B_SPLINE_CURVE", "B_SPLINE_CURVE_WITH_KNOTS", "RATIONAL_B_SPLINE_CURVE"};
    static const std::set<std::string> curveMarkers = {
        "BOUNDED_CURVE", "CURVE", "GEOMETRIC_REPRESENTATION_ITEM"};
    static const std::set<std::string> surfComps = {
        "B_SPLINE_SURFACE", "B_SPLINE_SURFACE_WITH_KNOTS", "RATIONAL_B_SPLINE_SURFACE"};
    static const std::set<std::string> surfMarkers = {
        "BOUNDED_SURFACE", "SURFACE", "GEOMETRIC_REPRESENTATION_ITEM"};
    const bool wantCurve = comps.count("B_SPLINE_CURVE")
                           || comps.count("B_SPLINE_CURVE_WITH_KNOTS")
                           || comps.count("RATIONAL_B_SPLINE_CURVE");
    const bool wantSurf = comps.count("B_SPLINE_SURFACE")
                          || comps.count("B_SPLINE_SURFACE_WITH_KNOTS")
                          || comps.count("RATIONAL_B_SPLINE_SURFACE");
    if (wantCurve == wantSurf) bad();
    const auto& splineComps = wantCurve ? curveComps : surfComps;
    const auto& markerComps = wantCurve ? curveMarkers : surfMarkers;
    for (const auto& kv : comps)
    {
        if (splineComps.count(kv.first)) continue;
        if (kv.first == "REPRESENTATION_ITEM")
        {
            if (kv.second.list.size() != 1 || kv.second.list[0].kind != Val::Str) bad();
            continue;
        }
        if (markerComps.count(kv.first))
        {
            if (!kv.second.list.empty()) bad();
            continue;
        }
        bad();   // SURFACE_CURVE / PCURVE / anything else: not supported
    }
    // optional name from REPRESENTATION_ITEM ('' when omitted)
    std::string name;
    const auto it = comps.find("REPRESENTATION_ITEM");
    if (it != comps.end()) name = it->second.list[0].word;
    Val nameV;
    nameV.kind = Val::Str;
    nameV.word = name;
    Entity e;
    e.present = true;
    if (wantCurve)
    {
        if (!comps.count("B_SPLINE_CURVE") || !comps.count("B_SPLINE_CURVE_WITH_KNOTS")
            || !comps.count("RATIONAL_B_SPLINE_CURVE"))
            bad();
        const Val& bs = comps["B_SPLINE_CURVE"];
        const Val& bw = comps["B_SPLINE_CURVE_WITH_KNOTS"];
        const Val& rat = comps["RATIONAL_B_SPLINE_CURVE"];
        if (bs.list.size() != 5 || bw.list.size() != 3 || rat.list.size() != 1) bad();
        e.type = "RATIONAL_B_SPLINE_CURVE";
        e.args.reserve(10);
        e.args.push_back(std::move(nameV));
        for (const Val& v : bs.list) e.args.push_back(v);
        for (const Val& v : bw.list) e.args.push_back(v);
        e.args.push_back(rat.list[0]);
        return e;
    }
    if (!comps.count("B_SPLINE_SURFACE") || !comps.count("B_SPLINE_SURFACE_WITH_KNOTS")
        || !comps.count("RATIONAL_B_SPLINE_SURFACE"))
        bad();
    const Val& ss = comps["B_SPLINE_SURFACE"];
    const Val& sw = comps["B_SPLINE_SURFACE_WITH_KNOTS"];
    const Val& rs = comps["RATIONAL_B_SPLINE_SURFACE"];
    if (ss.list.size() != 7 || sw.list.size() != 5 || rs.list.size() != 1) bad();
    e.type = "RATIONAL_B_SPLINE_SURFACE";
    e.args.reserve(14);
    e.args.push_back(std::move(nameV));
    for (const Val& v : ss.list) e.args.push_back(v);
    for (const Val& v : sw.list) e.args.push_back(v);
    e.args.push_back(rs.list[0]);
    return e;
}

void parseStep(const std::string& path, Files& f)
{
    std::ifstream in(path);
    if (!in) cfFatal("STEP: cannot open '" + path + "'");
    std::stringstream ss;
    ss << in.rdbuf();
    const std::string text = ss.str();
    if (text.find("ISO-10303-21") == std::string::npos)
        cfFatal("STEP: '" + path + "' is not an ISO-10303-21 exchange file");
    const std::size_t dataPos = text.find("DATA;");
    const std::size_t endPos = text.rfind("ENDSEC;");
    if (dataPos == std::string::npos)
        cfFatal("STEP: missing DATA section");
    const std::string body = text.substr(dataPos + 5,
                                         endPos == std::string::npos or endPos < dataPos
                                             ? std::string::npos
                                             : endPos - dataPos - 5);
    const auto stmts = splitStatements(body);
    for (const auto& st : stmts)
    {
        if (st.empty() || st[0] != '#')
        {
            // non-entity statements (e.g. leftover HEADER) are ignored here
            continue;
        }
        const std::size_t eq = st.find('=');
        if (eq == std::string::npos)
            cfFatal("STEP: malformed entity instance: " + st.substr(0, 60));
        int id = 0;
        {
            const std::string idText = trim(st.substr(1, eq - 1));
            if (idText.empty()) cfFatal("STEP: empty entity id");
            for (char c : idText)
            {
                if (!std::isdigit(static_cast<unsigned char>(c)))
                    cfFatal("STEP: malformed entity id #" + idText);
                id = id * 10 + (c - '0');
            }
        }
        const std::string rhs = trim(st.substr(eq + 1));
        if (rhs.empty()) cfFatal("STEP: empty definition for #" + std::to_string(id));
        if (rhs[0] == '(')
        {
            if (f.ents.count(id) && f.ents[id].present)
                cfFatal("STEP: duplicate entity #" + std::to_string(id));
            Entity ce = parseComplexEntity(rhs, id);
            f.ents[id] = std::move(ce);
            continue;
        }
        std::size_t p = 0;
        while (p < rhs.size() && (std::isalnum(static_cast<unsigned char>(rhs[p])) || rhs[p] == '_'))
            ++p;
        const std::string type = rhs.substr(0, p);
        if (type.empty() || p >= rhs.size() || rhs[p] != '(')
            cfFatal("STEP: malformed entity #" + std::to_string(id));
        if (f.ents.count(id) && f.ents[id].present)
            cfFatal("STEP: duplicate entity #" + std::to_string(id));
        ValParser vp(rhs, p);
        Val v = vp.parse();
        if (!vp.atEnd())
            cfFatal("STEP: trailing text after entity #" + std::to_string(id));
        Entity e;
        e.type = type;
        e.args = std::move(v.list);
        e.present = true;
        f.ents[id] = std::move(e);
    }
    if (f.ents.empty()) cfFatal("STEP: DATA section holds no entities");
}

// ------------------------------------------------------------------ geometry
Vector cartesianPoint(const Files& f, int ref)
{
    const Entity& e = f.get(ref, "CARTESIAN_POINT");
    const Val& c = f.arg(e, 1);
    if (!c.isList() || c.list.size() != 3 || !c.list[0].isNum() || !c.list[1].isNum()
        || !c.list[2].isNum())
        cfFatal("STEP: CARTESIAN_POINT #" + std::to_string(ref) + " is not a 3D point");
    Vector p{c.list[0].num, c.list[1].num, c.list[2].num};
    if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
        cfFatal("STEP: CARTESIAN_POINT #" + std::to_string(ref) + " is not finite");
    return f.active ? f.active->point(p) : p;
}

Vector direction(const Files& f, int ref)
{
    const Entity& e = f.get(ref, "DIRECTION");
    const Val& c = f.arg(e, 1);
    if (!c.isList() || c.list.size() != 3)
        cfFatal("STEP: DIRECTION #" + std::to_string(ref) + " is not a 3D direction");
    Vector d{c.list[0].num, c.list[1].num, c.list[2].num};
    if (f.active) d = f.active->dir(d);
    const scalar m = mag(d);
    if (!(m > 0) || !std::isfinite(m))
        cfFatal("STEP: DIRECTION #" + std::to_string(ref) + " is zero");
    return d / m;
}

Vector vertexPoint(const Files& f, int ref)
{
    const Entity& e = f.get(ref, "VERTEX_POINT");
    return cartesianPoint(f, f.refArg(e, 1));
}

struct Placement
{
    Vector o = Vector::zero();
    Vector x{1, 0, 0};
    Vector y{0, 1, 0};
    Vector z{0, 0, 1};
};

Placement placement(const Files& f, int ref)
{
    const Entity& e = f.get(ref, "AXIS2_PLACEMENT_3D");
    Placement pl;
    pl.o = cartesianPoint(f, f.refArg(e, 1));
    const Val& zArg = f.arg(e, 2);
    if (!zArg.isRef()) cfFatal("STEP: AXIS2_PLACEMENT_3D #" + std::to_string(ref)
                               + " has no axis direction");
    pl.z = direction(f, zArg.ref);
    const Val& xArg = f.arg(e, 3);
    if (xArg.isRef())
    {
        pl.x = direction(f, xArg.ref);
    }
    else
    {
        // derived / absent x direction: pick any perpendicular axis
        const Vector helper = std::abs(pl.z.x) < 0.9 ? Vector{1, 0, 0} : Vector{0, 1, 0};
        pl.x = helper - pl.z * dot(helper, pl.z);
        pl.x = pl.x / mag(pl.x);
    }
    const scalar d = dot(pl.x, pl.z);
    if (std::abs(d) > 1e-6)
        cfFatal("STEP: AXIS2_PLACEMENT_3D #" + std::to_string(ref)
                + " x and z directions are not orthogonal");
    pl.x = pl.x - pl.z * dot(pl.x, pl.z);
    pl.x = pl.x / mag(pl.x);
    pl.y = cross(pl.z, pl.x);
    return pl;
}

struct V2
{
    scalar u, v;
};

scalar cross2(const V2& a, const V2& b, const V2& c)
{
    return (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u);
}

// Ear clipping of a simple (possibly concave) CCW polygon in 2D. Collinear
// vertices are dropped first. Returns triangle vertex indices into `poly`.
bool pointInLoop(const V2& p, const std::vector<V2>& poly,
                 const std::vector<int>& ids)
{
    bool in = false;
    const std::size_t n = ids.size();
    for (std::size_t k = 0; k < n; ++k)
    {
        const V2& a = poly[ids[k]];
        const V2& b = poly[ids[(k + 1) % n]];
        const bool cross = ((a.v > p.v) != (b.v > p.v))
                           && (p.u < (b.u - a.u) * (p.v - a.v) / (b.v - a.v + 1e-300) + a.u);
        if (cross) in = !in;
    }
    return in;
}

bool segsProperIntersect(const V2& a, const V2& b, const V2& c, const V2& d,
                         scalar eps)
{
    auto orient = [](const V2& p, const V2& q, const V2& r)
    {
        return (q.u - p.u) * (r.v - p.v) - (q.v - p.v) * (r.u - p.u);
    };
    const scalar o1 = orient(a, b, c);
    const scalar o2 = orient(a, b, d);
    const scalar o3 = orient(c, d, a);
    const scalar o4 = orient(c, d, b);
    return ((o1 > eps && o2 < -eps) || (o1 < -eps && o2 > eps))
           && ((o3 > eps && o4 < -eps) || (o3 < -eps && o4 > eps));
}

// Merge hole loops into the outer loop with zero-width bridges (earcut's
// classic two-vertex bridge).  allUv holds every loop point; outer/holes are
// index lists (outer CCW, holes CW).  Returns the merged polygon as global
// indices; bridge duplicates refer to the same global vertex.
std::vector<int> bridgeHoles(const std::vector<V2>& allUv, std::vector<int> poly,
                             const std::vector<std::vector<int>>& holes,
                             const char* what)
{
    const scalar eps = 1e-18;
    for (std::size_t h = 0; h < holes.size(); ++h)
    {
        const auto& hole = holes[h];
        if (hole.empty()) cfFatal(std::string("STEP: ") + what + " empty inner loop");
        int hi = 0;
        for (int k = 1; k < static_cast<int>(hole.size()); ++k)
            if (allUv[hole[k]].u > allUv[hole[hi]].u) hi = k;
        const int hG = hole[hi];
        const V2 hv = allUv[hG];
        auto visible = [&](int vG) -> bool
        {
            const V2 vv = allUv[vG];
            if (std::hypot(vv.u - hv.u, vv.v - hv.v) <= eps) return false;
            // segment must not properly cross or touch any non-incident edge
            auto edgeBlocks = [&](int aG, int bG) -> bool
            {
                if (aG == vG || bG == vG || aG == hG || bG == hG) return false;
                const V2& a = allUv[aG];
                const V2& b = allUv[bG];
                if (segsProperIntersect(hv, vv, a, b, eps)) return true;
                // collinear point-on-segment
                const scalar cr = (b.u - a.u) * (vv.v - hv.v) - (b.v - a.v) * (vv.u - hv.u);
                if (std::abs(cr) <= 1e-15 * (1.0 + std::hypot(b.u-a.u, b.v-a.v)))
                {
                    const scalar dotp = (a.u-hv.u)*(vv.u-hv.u)+(a.v-hv.v)*(vv.v-hv.v);
                    const scalar len2 = (vv.u-hv.u)*(vv.u-hv.u)+(vv.v-hv.v)*(vv.v-hv.v);
                    if (dotp > len2 || dotp < -eps) return true;
                }
                return false;
            };
            for (std::size_t k = 0; k < poly.size(); ++k)
            {
                const int aG = poly[k];
                const int bG = poly[(k + 1) % poly.size()];
                if (aG == vG || bG == vG) continue;
                if (edgeBlocks(aG, bG)) return false;
            }
            for (std::size_t hh = 0; hh < holes.size(); ++hh)
            {
                const auto& loop = holes[hh];
                for (std::size_t k = 0; k < loop.size(); ++k)
                {
                    const int aG = loop[k];
                    const int bG = loop[(k + 1) % loop.size()];
                    if (hh == h && (aG == hG || bG == hG)) continue;
                    if (aG == vG || bG == vG || aG == hG || bG == hG) continue;
                    if (edgeBlocks(aG, bG)) return false;
                }
            }
            const V2 mid{0.5 * (hv.u + vv.u), 0.5 * (hv.v + vv.v)};
            if (!pointInLoop(mid, allUv, poly)) return false;
            for (std::size_t hh = 0; hh < holes.size(); ++hh)
                if (pointInLoop(mid, allUv, holes[hh])) return false;
            return true;
        };
        int bestPos = -1;
        scalar bestD2 = 1e300;
        for (int pos = 0; pos < static_cast<int>(poly.size()); ++pos)
        {
            const int vG = poly[pos];
            const scalar d2 = (allUv[vG].u - hv.u)*(allUv[vG].u - hv.u)
                              + (allUv[vG].v - hv.v)*(allUv[vG].v - hv.v);
            if (d2 >= bestD2) continue;
            if (!visible(vG)) continue;
            bestD2 = d2;
            bestPos = pos;
        }
        if (bestPos < 0)
            cfFatal(std::string("STEP: ") + what + " inner loop cannot be bridged to its outer loop");
        std::vector<int> insert;
        insert.push_back(hG);
        for (int k = 1; k < static_cast<int>(hole.size()); ++k)
            insert.push_back(hole[(hi + k) % hole.size()]);
        insert.push_back(hG);
        insert.push_back(poly[bestPos]);
        poly.insert(poly.begin() + bestPos + 1, insert.begin(), insert.end());
    }
    return poly;
}

std::vector<std::array<int, 3>> earClip(const std::vector<V2>& poly, scalar areaEps,
                                        const char* what, bool dropCollinear = true)
{
    const int n0 = static_cast<int>(poly.size());
    if (n0 < 3) cfFatal(std::string("STEP: ") + what + " loop has fewer than 3 vertices");
    // drop collinear vertices (keep first and last distinct)
    std::vector<int> idx;
    for (int i = 0; i < n0; ++i) idx.push_back(i);
    bool changed = true;
    while (dropCollinear && changed && idx.size() > 3)
    {
        changed = false;
        for (std::size_t k = 0; k < idx.size(); ++k)
        {
            const int a = idx[(k + idx.size() - 1) % idx.size()];
            const int b = idx[k];
            const int c = idx[(k + 1) % idx.size()];
            if (std::abs(cross2(poly[a], poly[b], poly[c])) <= areaEps)
            {
                idx.erase(idx.begin() + static_cast<std::ptrdiff_t>(k));
                changed = true;
                break;
            }
        }
    }
    std::vector<std::array<int, 3>> tris;
    auto inside = [](const V2& p, const V2& a, const V2& b, const V2& c) -> bool
    {
        const scalar d1 = cross2(a, b, p);
        const scalar d2 = cross2(b, c, p);
        const scalar d3 = cross2(c, a, p);
        return d1 >= -1e-300 && d2 >= -1e-300 && d3 >= -1e-300;
    };
    while (idx.size() > 3)
    {
        bool found = false;
        const std::size_t m = idx.size();
        for (std::size_t k = 0; k < m; ++k)
        {
            const int a = idx[(k + m - 1) % m];
            const int b = idx[k];
            const int c = idx[(k + 1) % m];
            if (cross2(poly[a], poly[b], poly[c]) <= areaEps) continue; // reflex or flat
            bool empty = true;
            for (std::size_t j = 0; j < m; ++j)
            {
                const int o = idx[j];
                if (o == a || o == b || o == c) continue;
                if ((poly[o].u == poly[a].u && poly[o].v == poly[a].v)
                    || (poly[o].u == poly[b].u && poly[o].v == poly[b].v)
                    || (poly[o].u == poly[c].u && poly[o].v == poly[c].v)) continue;
                if (inside(poly[o], poly[a], poly[b], poly[c]))
                {
                    empty = false;
                    break;
                }
            }
            if (!empty) continue;
            tris.push_back({a, b, c});
            idx.erase(idx.begin() + static_cast<std::ptrdiff_t>(k));
            found = true;
            break;
        }
        if (!found) cfFatal(std::string("STEP: ") + what + " loop is not a simple polygon");
    }
    if (idx.size() == 3)
    {
        if (std::abs(cross2(poly[idx[0]], poly[idx[1]], poly[idx[2]])) > areaEps)
            tris.push_back({idx[0], idx[1], idx[2]});
    }
    if (tris.empty()) cfFatal(std::string("STEP: ") + what + " face triangulated to nothing");
    return tris;
}

struct CircleGeometry
{
    Placement pl;
    scalar radius = 0;
};

CircleGeometry readCircle(const Files& f, int ref)
{
    const Entity& c = f.get(ref, "CIRCLE");
    CircleGeometry g;
    g.pl = placement(f, f.refArg(c, 1));
    const Val& rv = f.arg(c, 2);
    if (!rv.isNum()) cfFatal("STEP: CIRCLE #" + std::to_string(ref) + " radius is not a number");
    g.radius = rv.num;
    if (!(g.radius > 0) || !std::isfinite(g.radius))
        cfFatal("STEP: CIRCLE #" + std::to_string(ref) + " radius must be positive and finite");
    return g;
}

int circleSegments(scalar radius, scalar tolerance)
{
    int n = 8;
    const scalar c = tolerance / radius;
    if (c < 2.0)
    {
        const scalar thetaMax = 2.0 * std::acos(std::max(-1.0, 1.0 - c));
        if (thetaMax > 0)
            n = static_cast<int>(std::ceil(2.0 * 3.14159265358979323846 / thetaMax));
    }
    n = std::max(n, 8);
    n = std::min(n, 4096);
    return n;
}

int arcSegments(scalar radius, scalar tolerance, scalar span)
{
    const scalar c = tolerance / radius;
    scalar thetaMax = 3.14159265358979323846;
    if (c < 2.0)
        thetaMax = 2.0 * std::acos(std::max(-1.0, 1.0 - c));
    if (!(thetaMax > 0)) thetaMax = 3.14159265358979323846;
    int n = static_cast<int>(std::ceil(span / thetaMax));
    n = std::max(n, 1);
    n = std::min(n, 4096);
    return n;
}

Vector circlePoint(const CircleGeometry& g, scalar angle, scalar s)
{
    return g.pl.o + g.pl.x * (g.radius * std::cos(angle))
         + g.pl.y * (g.radius * std::sin(angle)) + g.pl.z * s;
}

// ---------------------------------------------------------------- 5.742/5.743 b-spline
struct BSplineCurveData
{
    int degree = 0;
    std::vector<Vector> ctrl;     // n + 1 control points
    std::vector<scalar> knots;    // expanded knot vector, n + degree + 2 entries
    std::vector<scalar> weights;  // 5.743: rational weights (empty = non-rational)
    bool rational() const { return !weights.empty(); }
};

// Read a non-rational B_SPLINE_CURVE_WITH_KNOTS simple entity, or the
// RATIONAL_B_SPLINE_CURVE entity synthesised from a STEP complex entity
// instance by parseComplexEntity (5.743):
//   [name,] degree, control_points_list, curve_form, closed_curve,
//   self_intersect, knot_multiplicities, knots, knot_spec [, weights]
BSplineCurveData readBSplineCurve(const Files& f, int ref)
{
    const Entity& e = f.entity(ref);
    if (e.type != "B_SPLINE_CURVE_WITH_KNOTS" && e.type != "RATIONAL_B_SPLINE_CURVE")
        cfFatal("STEP: #" + std::to_string(ref) + " is " + e.type
                + ", expected B_SPLINE_CURVE_WITH_KNOTS or RATIONAL_B_SPLINE_CURVE");
    const std::string et = e.type;
    const bool rational = e.type == "RATIONAL_B_SPLINE_CURVE";
    std::size_t base = 0;
    if (!e.args.empty() && e.args[0].kind == Val::Str) base = 1;  // optional name
    if (e.args.size() != base + (rational ? 9u : 8u))
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " has an unexpected argument count");
    auto argAt = [&](std::size_t i) -> const Val& { return e.args[base + i]; };
    BSplineCurveData c;
    const Val& degV = argAt(0);
    if (!degV.isNum())
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " degree is not a number");
    const scalar degR = degV.num;
    if (!(degR >= 1) || degR > 25 || std::floor(degR) != degR)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " degree must be an integer in [1, 25]");
    c.degree = static_cast<int>(degR);
    const Val& cps = argAt(1);
    if (!cps.isList() || cps.list.size() < 2)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " control_points_list is not a list of at least 2 points");
    for (const Val& pv : cps.list)
    {
        if (!pv.isRef())
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " control point is not a reference");
        c.ctrl.push_back(cartesianPoint(f, pv.ref));
    }
    if (static_cast<int>(c.ctrl.size()) < c.degree + 1)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " has fewer control points than degree + 1");
    for (std::size_t i = 2; i <= 4; ++i)
    {
        const Val& v = argAt(i);
        if (v.kind != Val::Enum && v.kind != Val::None)
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " argument " + std::to_string(base + i + 1) + " is malformed");
    }
    const Val& multV = argAt(5);
    const Val& knotV = argAt(6);
    if (!multV.isList() || !knotV.isList() || multV.list.empty()
        || multV.list.size() != knotV.list.size())
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " knot multiplicities do not match the knot list");
    scalar prev = 0;
    bool havePrev = false;
    for (std::size_t i = 0; i < multV.list.size(); ++i)
    {
        const Val& mv = multV.list[i];
        const Val& kv = knotV.list[i];
        if (!mv.isNum() || !kv.isNum())
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " knot/multiplicity is not a number");
        const scalar mR = mv.num;
        if (!(mR >= 1) || std::floor(mR) != mR)
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " knot multiplicity must be a positive integer");
        const scalar kvr = kv.num;
        if (!std::isfinite(kvr))
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " knot value is not finite");
        if (havePrev && !(kvr > prev))
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " knot values are not strictly increasing");
        prev = kvr;
        havePrev = true;
        const int m = static_cast<int>(mR);
        const int maxMult = (i == 0 || i + 1 == multV.list.size()) ? c.degree + 1
                                                                   : c.degree;
        if (m > maxMult)
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " knot multiplicity exceeds the degree limit");
        for (int k = 0; k < m; ++k) c.knots.push_back(kvr);
    }
    const std::size_t want = c.ctrl.size() + static_cast<std::size_t>(c.degree) + 1;
    if (c.knots.size() != want)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " knot vector length does not match the control point count");
    const Val& specV = argAt(7);
    if (specV.kind != Val::Enum)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " has no knot_spec flag");
    if (rational)
    {
        const Val& wv = argAt(8);
        if (!wv.isList())
            cfFatal("STEP: RATIONAL_B_SPLINE_CURVE #" + std::to_string(ref)
                    + " weights are not a list");
        if (wv.list.size() != c.ctrl.size())
            cfFatal("STEP: RATIONAL_B_SPLINE_CURVE #" + std::to_string(ref)
                    + " weight count does not match the control point count");
        for (const Val& x : wv.list)
        {
            if (!x.isNum())
                cfFatal("STEP: RATIONAL_B_SPLINE_CURVE #" + std::to_string(ref)
                        + " weight is not a number");
            if (!(x.num > 0) || !std::isfinite(x.num))
                cfFatal("STEP: RATIONAL_B_SPLINE_CURVE #" + std::to_string(ref)
                        + " weights must be positive and finite");
            c.weights.push_back(x.num);
        }
    }
    return c;
}

// de Boor evaluation of the curve at u clamped to its knot domain
// [knots[degree], knots[n + 1]] (non-rational; kept bit-identical for 5.742).
Vector evalBSpline(const BSplineCurveData& c, scalar u)
{
    const int n = static_cast<int>(c.ctrl.size()) - 1;
    const int p = c.degree;
    if (u < c.knots[p]) u = c.knots[p];
    if (u > c.knots[n + 1]) u = c.knots[n + 1];
    int span = p;
    while (span < n && u >= c.knots[span + 1]) ++span;
    std::vector<Vector> d;
    d.reserve(static_cast<std::size_t>(p) + 1);
    for (int j = 0; j <= p; ++j) d.push_back(c.ctrl[span - p + j]);
    for (int r = 1; r <= p; ++r)
    {
        for (int j = p; j >= r; --j)
        {
            const scalar den = c.knots[span + 1 + j - r] - c.knots[span - p + j];
            const scalar a = den > 0 ? (u - c.knots[span - p + j]) / den : 0.0;
            d[j] = d[j - 1] * (1.0 - a) + d[j] * a;
        }
    }
    return d[p];
}

// 5.743 (NURBS): rational de Boor in homogeneous coordinates — control points
// scaled by their weights, blended in 4D (xyz and w), divided by the blended
// weight at the end.
Vector evalRationalBSpline(const BSplineCurveData& c, scalar u)
{
    const int n = static_cast<int>(c.ctrl.size()) - 1;
    const int p = c.degree;
    if (u < c.knots[p]) u = c.knots[p];
    if (u > c.knots[n + 1]) u = c.knots[n + 1];
    int span = p;
    while (span < n && u >= c.knots[span + 1]) ++span;
    std::vector<Vector> d;
    std::vector<scalar> w;
    d.reserve(static_cast<std::size_t>(p) + 1);
    w.reserve(static_cast<std::size_t>(p) + 1);
    for (int j = 0; j <= p; ++j)
    {
        const int idx = span - p + j;
        d.push_back(c.ctrl[idx] * c.weights[idx]);
        w.push_back(c.weights[idx]);
    }
    for (int r = 1; r <= p; ++r)
    {
        for (int j = p; j >= r; --j)
        {
            const scalar den = c.knots[span + 1 + j - r] - c.knots[span - p + j];
            const scalar a = den > 0 ? (u - c.knots[span - p + j]) / den : 0.0;
            d[j] = d[j - 1] * (1.0 - a) + d[j] * a;
            w[j] = w[j - 1] * (1.0 - a) + w[j] * a;
        }
    }
    return d[p] / w[p];
}

Vector evalBSplineCurve(const BSplineCurveData& c, scalar u)
{
    return c.rational() ? evalRationalBSpline(c, u) : evalBSpline(c, u);
}

// Adaptive chord-height sampling: split [ua, ub] while the curve midpoint
// deviates from the chord by more than half the tolerance (depth cap 24,
// total point cap enforced by sampleBSpline).
void bsplineRefine(const BSplineCurveData& c, scalar ua, scalar ub, const Vector& pa,
                   const Vector& pb, scalar tol, int depth, std::vector<Vector>& out,
                   std::size_t limit)
{
    if (depth >= 24 || out.size() >= limit) return;
    const scalar um = 0.5 * (ua + ub);
    const Vector pm = evalBSplineCurve(c, um);
    const Vector chord = pb - pa;
    const scalar len = mag(chord);
    const scalar dev = len > 0 ? mag(cross(pm - pa, chord)) / len : mag(pm - pa);
    if (dev <= 0.5 * tol) return;
    bsplineRefine(c, ua, um, pa, pm, tol, depth + 1, out, limit);
    out.push_back(pm);
    bsplineRefine(c, um, ub, pm, pb, tol, depth + 1, out, limit);
}

// Sample the whole curve in increasing parameter order, including both
// domain endpoints and every distinct knot value. More than 4096 points at
// the requested tolerance is refused loudly (not silently coarsened).
std::vector<Vector> sampleBSpline(const BSplineCurveData& c, scalar tol)
{
    const std::size_t limit = 4096;
    const int n = static_cast<int>(c.ctrl.size()) - 1;
    std::vector<scalar> breaks;
    for (int i = c.degree; i <= n + 1; ++i)
        if (breaks.empty() || c.knots[i] > breaks.back()) breaks.push_back(c.knots[i]);
    std::vector<Vector> pts;
    pts.push_back(evalBSplineCurve(c, breaks.front()));
    for (std::size_t i = 0; i + 1 < breaks.size(); ++i)
    {
        const scalar ua = breaks[i], ub = breaks[i + 1];
        const Vector pa = evalBSplineCurve(c, ua);
        const Vector pb = evalBSplineCurve(c, ub);
        bsplineRefine(c, ua, ub, pa, pb, tol, 0, pts, limit);
        if (mag(pb - pts.back()) > 0) pts.push_back(pb);
    }
    if (pts.size() >= limit)
        cfFatal("STEP: B-spline curve discretisation exceeds 4096 points at this"
                " tolerance");
    std::vector<Vector> clean;
    clean.reserve(pts.size());
    for (const Vector& p : pts)
        if (clean.empty() || mag(clean.back() - p) > 0) clean.push_back(p);
    return clean;
}

// ---------------------------------------------------------------- 5.744 b-spline surface
struct BSplineSurfaceData
{
    int ude = 0;
    int vde = 0;
    int uCount = 0;              // control net rows (u)
    int vCount = 0;              // control net columns (v)
    bool uClosed = false;
    bool vClosed = false;
    std::vector<Vector> ctrl;    // ctrl[i * vCount + j]
    std::vector<scalar> uKnots;  // expanded knot vector (uCount + ude + 1)
    std::vector<scalar> vKnots;  // expanded knot vector (vCount + vde + 1)
    std::vector<scalar> weights; // 5.745: rational weights (empty = non-rational)
    bool rational() const { return !weights.empty(); }
};

void readSurfaceKnots(const std::string& et, int ref, const Val& multV,
                      const Val& knotV, int degree, int ctrlCount,
                      const char* dir, std::vector<scalar>& knots)
{
    if (!multV.isList() || !knotV.isList() || multV.list.empty()
        || multV.list.size() != knotV.list.size())
        cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                + " knot multiplicities do not match the knot list");
    scalar prev = 0;
    bool havePrev = false;
    for (std::size_t i = 0; i < multV.list.size(); ++i)
    {
        const Val& mv = multV.list[i];
        const Val& kv = knotV.list[i];
        if (!mv.isNum() || !kv.isNum())
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                    + " knot/multiplicity is not a number");
        const scalar mR = mv.num;
        if (!(mR >= 1) || std::floor(mR) != mR)
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                    + " knot multiplicity must be a positive integer");
        const scalar kvr = kv.num;
        if (!std::isfinite(kvr))
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                    + " knot value is not finite");
        if (havePrev && !(kvr > prev))
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                    + " knot values are not strictly increasing");
        prev = kvr;
        havePrev = true;
        const int m = static_cast<int>(mR);
        const int maxMult = (i == 0 || i + 1 == multV.list.size()) ? degree + 1
                                                                  : degree;
        if (m > maxMult)
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                    + " knot multiplicity exceeds the degree limit");
        for (int k = 0; k < m; ++k) knots.push_back(kvr);
    }
    const std::size_t want = static_cast<std::size_t>(ctrlCount)
                           + static_cast<std::size_t>(degree) + 1;
    if (knots.size() != want)
        cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                + " knot vector length does not match the control point count");
}

// Read the non-rational B_SPLINE_SURFACE_WITH_KNOTS simple entity, or the
// RATIONAL_B_SPLINE_SURFACE entity synthesised from a STEP complex entity
// instance by parseComplexEntity (5.745):
//   [name,] u_degree, v_degree, control_points_list, surface_form, u_closed,
//   v_closed, self_intersect, u_multiplicities, v_multiplicities, u_knots,
//   v_knots, knot_spec [, weights]
BSplineSurfaceData readBSplineSurface(const Files& f, int ref)
{
    const Entity& e = f.entity(ref);
    if (e.type != "B_SPLINE_SURFACE_WITH_KNOTS"
        && e.type != "RATIONAL_B_SPLINE_SURFACE")
        cfFatal("STEP: #" + std::to_string(ref) + " is " + e.type
                + ", expected B_SPLINE_SURFACE_WITH_KNOTS or"
                  " RATIONAL_B_SPLINE_SURFACE");
    const std::string et = e.type;
    const bool rational = e.type == "RATIONAL_B_SPLINE_SURFACE";
    std::size_t base = 0;
    if (!e.args.empty() && e.args[0].kind == Val::Str) base = 1;
    if (e.args.size() != base + (rational ? 13u : 12u))
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " has an unexpected argument count");
    auto argAt = [&](std::size_t i) -> const Val& { return e.args[base + i]; };
    auto readDeg = [&](const Val& v, const char* dir) -> int
    {
        if (!v.isNum())
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                    + " degree is not a number");
        const scalar r = v.num;
        if (!(r >= 1) || r > 25 || std::floor(r) != r)
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " " + dir
                    + " degree must be an integer in [1, 25]");
        return static_cast<int>(r);
    };
    BSplineSurfaceData s;
    s.ude = readDeg(argAt(0), "u");
    s.vde = readDeg(argAt(1), "v");
    const Val& net = argAt(2);
    if (!net.isList() || net.list.size() < 2)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " control_points_list is not a list of at least 2 rows");
    std::size_t cols = 0;
    for (const Val& row : net.list)
    {
        if (!row.isList() || row.list.size() < 2)
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " control_points_list row is not a list of at least 2 points");
        if (cols == 0)
            cols = row.list.size();
        else if (row.list.size() != cols)
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " control_points_list rows do not have equal length");
        for (const Val& pv : row.list)
        {
            if (!pv.isRef())
                cfFatal("STEP: " + et + " #" + std::to_string(ref)
                        + " control point is not a reference");
            s.ctrl.push_back(cartesianPoint(f, pv.ref));
        }
    }
    s.uCount = static_cast<int>(net.list.size());
    s.vCount = static_cast<int>(cols);
    if (s.uCount < s.ude + 1)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " has fewer control rows than u degree + 1");
    if (s.vCount < s.vde + 1)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " has fewer control columns than v degree + 1");
    for (std::size_t i = 3; i <= 6; ++i)
    {
        const Val& v = argAt(i);
        if (v.kind != Val::Enum && v.kind != Val::None)
            cfFatal("STEP: " + et + " #" + std::to_string(ref) + " argument "
                    + std::to_string(base + i + 1) + " is malformed");
    }
    s.uClosed = argAt(4).kind == Val::Enum && argAt(4).isTrue();
    s.vClosed = argAt(5).kind == Val::Enum && argAt(5).isTrue();
    readSurfaceKnots(et, ref, argAt(7), argAt(9), s.ude, s.uCount, "u", s.uKnots);
    readSurfaceKnots(et, ref, argAt(8), argAt(10), s.vde, s.vCount, "v", s.vKnots);
    if (argAt(11).kind != Val::Enum)
        cfFatal("STEP: " + et + " #" + std::to_string(ref)
                + " has no knot_spec flag");
    if (rational)
    {
        const Val& wv = argAt(12);
        if (!wv.isList())
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " weights are not a list");
        if (wv.list.size() != static_cast<std::size_t>(s.uCount))
            cfFatal("STEP: " + et + " #" + std::to_string(ref)
                    + " weight grid does not match the control net");
        for (const Val& row : wv.list)
        {
            if (!row.isList()
                || row.list.size() != static_cast<std::size_t>(s.vCount))
                cfFatal("STEP: " + et + " #" + std::to_string(ref)
                        + " weight grid does not match the control net");
            for (const Val& x : row.list)
            {
                if (!x.isNum())
                    cfFatal("STEP: " + et + " #" + std::to_string(ref)
                            + " weight is not a number");
                if (!(x.num > 0) || !std::isfinite(x.num))
                    cfFatal("STEP: " + et + " #" + std::to_string(ref)
                            + " weights must be positive and finite");
                s.weights.push_back(x.num);
            }
        }
    }
    return s;
}

// Tensor-product de Boor surface point at (u, v), clamped to its knot domains
// [uKnots[ude], uKnots[uCount]] x [vKnots[vde], vKnots[vCount]].
Vector evalBSplineSurface(const BSplineSurfaceData& s, scalar u, scalar v)
{
    const int nu = s.uCount - 1;
    const int nv = s.vCount - 1;
    const int p = s.ude;
    const int q = s.vde;
    if (u < s.uKnots[p]) u = s.uKnots[p];
    if (u > s.uKnots[nu + 1]) u = s.uKnots[nu + 1];
    if (v < s.vKnots[q]) v = s.vKnots[q];
    if (v > s.vKnots[nv + 1]) v = s.vKnots[nv + 1];
    int su = p;
    while (su < nu && u >= s.uKnots[su + 1]) ++su;
    int sv = q;
    while (sv < nv && v >= s.vKnots[sv + 1]) ++sv;
    Vector tmp[26];
    for (int i = 0; i <= p; ++i)
    {
        Vector d[26];
        const std::size_t rowBase = static_cast<std::size_t>(su - p + i) * s.vCount;
        for (int j = 0; j <= q; ++j)
            d[j] = s.ctrl[rowBase + static_cast<std::size_t>(sv - q + j)];
        for (int r = 1; r <= q; ++r)
        {
            for (int j = q; j >= r; --j)
            {
                const scalar den = s.vKnots[sv + 1 + j - r] - s.vKnots[sv - q + j];
                const scalar a = den > 0 ? (v - s.vKnots[sv - q + j]) / den : 0.0;
                d[j] = d[j - 1] * (1.0 - a) + d[j] * a;
            }
        }
        tmp[i] = d[q];
    }
    for (int r = 1; r <= p; ++r)
    {
        for (int j = p; j >= r; --j)
        {
            const scalar den = s.uKnots[su + 1 + j - r] - s.uKnots[su - p + j];
            const scalar a = den > 0 ? (u - s.uKnots[su - p + j]) / den : 0.0;
            tmp[j] = tmp[j - 1] * (1.0 - a) + tmp[j] * a;
        }
    }
    return tmp[p];
}

// 5.745 (NURBSURF): rational tensor-product de Boor in homogeneous
// coordinates — control points scaled by their weights, points and weights
// blended together (v then u), divided by the blended weight at the end.
Vector evalRationalBSplineSurface(const BSplineSurfaceData& s, scalar u, scalar v)
{
    const int nu = s.uCount - 1;
    const int nv = s.vCount - 1;
    const int p = s.ude;
    const int q = s.vde;
    if (u < s.uKnots[p]) u = s.uKnots[p];
    if (u > s.uKnots[nu + 1]) u = s.uKnots[nu + 1];
    if (v < s.vKnots[q]) v = s.vKnots[q];
    if (v > s.vKnots[nv + 1]) v = s.vKnots[nv + 1];
    int su = p;
    while (su < nu && u >= s.uKnots[su + 1]) ++su;
    int sv = q;
    while (sv < nv && v >= s.vKnots[sv + 1]) ++sv;
    Vector tmp[26];
    scalar tw[26];
    for (int i = 0; i <= p; ++i)
    {
        Vector d[26];
        scalar dw[26];
        const std::size_t rowBase = static_cast<std::size_t>(su - p + i) * s.vCount;
        for (int j = 0; j <= q; ++j)
        {
            const std::size_t idx = rowBase + static_cast<std::size_t>(sv - q + j);
            dw[j] = s.weights[idx];
            d[j] = s.ctrl[idx] * s.weights[idx];
        }
        for (int r = 1; r <= q; ++r)
        {
            for (int j = q; j >= r; --j)
            {
                const scalar den = s.vKnots[sv + 1 + j - r] - s.vKnots[sv - q + j];
                const scalar a = den > 0 ? (v - s.vKnots[sv - q + j]) / den : 0.0;
                d[j] = d[j - 1] * (1.0 - a) + d[j] * a;
                dw[j] = dw[j - 1] * (1.0 - a) + dw[j] * a;
            }
        }
        tmp[i] = d[q];
        tw[i] = dw[q];
    }
    for (int r = 1; r <= p; ++r)
    {
        for (int j = p; j >= r; --j)
        {
            const scalar den = s.uKnots[su + 1 + j - r] - s.uKnots[su - p + j];
            const scalar a = den > 0 ? (u - s.uKnots[su - p + j]) / den : 0.0;
            tmp[j] = tmp[j - 1] * (1.0 - a) + tmp[j] * a;
            tw[j] = tw[j - 1] * (1.0 - a) + tw[j] * a;
        }
    }
    return tmp[p] / tw[p];
}

Vector evalSurfacePoint(const BSplineSurfaceData& s, scalar u, scalar v)
{
    return s.rational() ? evalRationalBSplineSurface(s, u, v)
                        : evalBSplineSurface(s, u, v);
}

std::vector<scalar> surfaceBreaks(const std::vector<scalar>& knots, int degree,
                                  int count)
{
    const int n = count - 1;
    std::vector<scalar> br;
    for (int i = degree; i <= n + 1; ++i)
        if (br.empty() || knots[i] > br.back()) br.push_back(knots[i]);
    return br;
}

// Tessellate a bound-free closed B-spline surface face: uniform grid with
// subU/subV cells per knot span, both doubled until every cell passes a
// 5-point flatness test (centre and four edge midpoints against their
// bilinear averages) within tol/2; hard 16384-point cap. Triangles wrap in
// both parameter directions and are oriented outward (positive signed volume).
std::vector<StlTriangle> tessellateClosedBSplineSurface(const BSplineSurfaceData& s,
                                                        scalar tol, int faceId)
{
    const std::string what =
        std::string(s.rational() ? "RATIONAL_B_SPLINE_SURFACE"
                                 : "B_SPLINE_SURFACE_WITH_KNOTS")
        + " face #" + std::to_string(faceId);
    const std::vector<scalar> bU = surfaceBreaks(s.uKnots, s.ude, s.uCount);
    const std::vector<scalar> bV = surfaceBreaks(s.vKnots, s.vde, s.vCount);
    if (bU.size() < 2 || bV.size() < 2)
        cfFatal("STEP: " + what + " has a degenerate knot domain");
    const std::size_t cap = 16384;
    int subU = 1, subV = 1;
    std::vector<scalar> us, vs;
    std::vector<Vector> pts;
    for (;;)
    {
        const std::size_t nU = (bU.size() - 1) * static_cast<std::size_t>(subU);
        const std::size_t nV = (bV.size() - 1) * static_cast<std::size_t>(subV);
        if (nU * nV > cap)
            cfFatal("STEP: " + what + " discretisation exceeds 16384 points at this"
                    " tolerance");
        us.clear();
        vs.clear();
        us.reserve(nU);
        vs.reserve(nV);
        for (std::size_t k = 0; k + 1 < bU.size(); ++k)
            for (int t = 0; t < subU; ++t)
                us.push_back(bU[k] + (bU[k + 1] - bU[k]) * static_cast<scalar>(t)
                                        / static_cast<scalar>(subU));
        for (std::size_t k = 0; k + 1 < bV.size(); ++k)
            for (int t = 0; t < subV; ++t)
                vs.push_back(bV[k] + (bV[k + 1] - bV[k]) * static_cast<scalar>(t)
                                        / static_cast<scalar>(subV));
        pts.assign(nU * nV, Vector{0, 0, 0});
        for (std::size_t i = 0; i < nU; ++i)
            for (std::size_t j = 0; j < nV; ++j)
                pts[i * nV + j] = evalSurfacePoint(s, us[i], vs[j]);
        bool need = false;
        const scalar half = 0.5 * tol;
        for (std::size_t i = 0; i < nU && !need; ++i)
        {
            const std::size_t in = (i + 1) % nU;
            const scalar ui = us[i];
            const scalar un = (i + 1 < nU) ? us[i + 1] : bU.back();
            const scalar um = 0.5 * (ui + un);
            for (std::size_t j = 0; j < nV; ++j)
            {
                const std::size_t jn = (j + 1) % nV;
                const scalar vj = vs[j];
                const scalar vn = (j + 1 < nV) ? vs[j + 1] : bV.back();
                const scalar vm = 0.5 * (vj + vn);
                const Vector p00 = pts[i * nV + j];
                const Vector p10 = pts[in * nV + j];
                const Vector p11 = pts[in * nV + jn];
                const Vector p01 = pts[i * nV + jn];
                if (mag(evalSurfacePoint(s, um, vm)
                        - (p00 + p10 + p11 + p01) * 0.25) > half
                    || mag(evalSurfacePoint(s, um, vj) - (p00 + p10) * 0.5) > half
                    || mag(evalSurfacePoint(s, um, vn) - (p01 + p11) * 0.5) > half
                    || mag(evalSurfacePoint(s, ui, vm) - (p00 + p01) * 0.5) > half
                    || mag(evalSurfacePoint(s, un, vm) - (p10 + p11) * 0.5) > half)
                {
                    need = true;
                    break;
                }
            }
        }
        if (!need) break;
        subU *= 2;
        subV *= 2;
    }
    const std::size_t nU = us.size();
    const std::size_t nV = vs.size();
    std::vector<StlTriangle> tris;
    tris.reserve(2 * nU * nV);
    for (std::size_t i = 0; i < nU; ++i)
    {
        const std::size_t in = (i + 1) % nU;
        for (std::size_t j = 0; j < nV; ++j)
        {
            const std::size_t jn = (j + 1) % nV;
            const Vector a = pts[i * nV + j];
            const Vector bb = pts[in * nV + j];
            const Vector c = pts[in * nV + jn];
            const Vector d = pts[i * nV + jn];
            tris.push_back(StlTriangle{a, bb, c});
            tris.push_back(StlTriangle{a, c, d});
        }
    }
    scalar vol6 = 0;
    for (const auto& t : tris) vol6 += dot(t.a, cross(t.b, t.c));
    if (vol6 < 0)
        for (auto& t : tris) std::swap(t.b, t.c);
    for (const auto& t : tris)
    {
        const scalar a = 0.5 * mag(cross(t.b - t.a, t.c - t.a));
        if (!(a > 0))
            cfFatal("STEP: " + what + " produced a zero-area triangle");
    }
    return tris;
}

// 5.747 (BSPOLE): tessellate a pole-closed B-spline / rational B-spline
// surface (u periodic, v clamped with coincident pole rows at both ends).
// Adaptive uniform grid per knot span with the same 5-point flatness test
// (degenerate pole edges skipped), one triangle per pole cell and two per
// interior cell, wrapped in u and oriented outward by positive signed volume.
std::vector<StlTriangle> tessellatePoleBSplineSurface(const BSplineSurfaceData& s,
                                                      scalar tol, int faceId)
{
    const std::string what =
        std::string(s.rational() ? "RATIONAL_B_SPLINE_SURFACE"
                                 : "B_SPLINE_SURFACE_WITH_KNOTS")
        + " face #" + std::to_string(faceId);
    const std::vector<scalar> bU = surfaceBreaks(s.uKnots, s.ude, s.uCount);
    const std::vector<scalar> bV = surfaceBreaks(s.vKnots, s.vde, s.vCount);
    if (bU.size() < 2 || bV.size() < 2)
        cfFatal("STEP: " + what + " has a degenerate knot domain");
    const std::size_t cap = 16384;
    int subU = 1, subV = 1;
    std::vector<scalar> us, vs;
    std::vector<Vector> pts;
    for (;;)
    {
        const std::size_t nU = (bU.size() - 1) * static_cast<std::size_t>(subU);
        const std::size_t nV = (bV.size() - 1) * static_cast<std::size_t>(subV) + 1;
        if (nU * nV > cap)
            cfFatal("STEP: " + what + " discretisation exceeds 16384 points at this"
                    " tolerance");
        us.clear();
        vs.clear();
        us.reserve(nU);
        vs.reserve(nV);
        for (std::size_t k = 0; k + 1 < bU.size(); ++k)
            for (int t = 0; t < subU; ++t)
                us.push_back(bU[k] + (bU[k + 1] - bU[k]) * static_cast<scalar>(t)
                                        / static_cast<scalar>(subU));
        for (std::size_t k = 0; k + 1 < bV.size(); ++k)
            for (int t = 0; t < subV; ++t)
                vs.push_back(bV[k] + (bV[k + 1] - bV[k]) * static_cast<scalar>(t)
                                        / static_cast<scalar>(subV));
        vs.push_back(bV.back());
        pts.assign(nU * nV, Vector{0, 0, 0});
        for (std::size_t i = 0; i < nU; ++i)
            for (std::size_t j = 0; j < nV; ++j)
                pts[i * nV + j] = evalSurfacePoint(s, us[i], vs[j]);
        bool need = false;
        const scalar half = 0.5 * tol;
        for (std::size_t i = 0; i < nU && !need; ++i)
        {
            const std::size_t in = (i + 1) % nU;
            const scalar ui = us[i];
            const scalar un = (i + 1 < nU) ? us[i + 1] : bU.back();
            const scalar um = 0.5 * (ui + un);
            for (std::size_t j = 0; j + 1 < nV; ++j)
            {
                const scalar vj = vs[j];
                const scalar vn = vs[j + 1];
                const scalar vm = 0.5 * (vj + vn);
                const Vector p00 = pts[i * nV + j];
                const Vector p10 = pts[in * nV + j];
                const Vector p01 = pts[i * nV + j + 1];
                const Vector p11 = pts[in * nV + j + 1];
                const bool north = (j == 0);
                const bool south = (j + 2 == nV);
                const Vector midTop = evalSurfacePoint(s, um, vn);
                const Vector midBot = evalSurfacePoint(s, um, vj);
                const Vector midC = evalSurfacePoint(s, um, vm);
                if (mag(midTop - (p01 + p11) * 0.5) > half
                    || mag(midBot - (p00 + p10) * 0.5) > half
                    || mag(midC - (north ? (p01 + p11 + p00) / 3.0
                                         : (south ? (p00 + p10 + p01) / 3.0
                                                  : (p00 + p10 + p11 + p01) * 0.25)))
                           > half
                    || (!north && mag(evalSurfacePoint(s, ui, vm)
                                      - (p00 + p01) * 0.5) > half)
                    || (!south && mag(evalSurfacePoint(s, un, vm)
                                      - (p10 + p11) * 0.5) > half))
                {
                    need = true;
                    break;
                }
            }
        }
        if (!need) break;
        subU *= 2;
        subV *= 2;
    }
    const std::size_t nU = us.size();
    const std::size_t nV = vs.size();
    std::vector<StlTriangle> tris;
    tris.reserve(2 * nU * (nV - 1));
    for (std::size_t i = 0; i < nU; ++i)
    {
        const std::size_t in = (i + 1) % nU;
        for (std::size_t j = 0; j + 1 < nV; ++j)
        {
            const Vector a = pts[i * nV + j];
            const Vector bb = pts[in * nV + j];
            const Vector c = pts[in * nV + j + 1];
            const Vector d = pts[i * nV + j + 1];
            if (j == 0) tris.push_back(StlTriangle{a, c, d});
            else if (j + 2 == nV) tris.push_back(StlTriangle{a, bb, c});
            else
            {
                tris.push_back(StlTriangle{a, bb, c});
                tris.push_back(StlTriangle{a, c, d});
            }
        }
    }
    scalar vol6 = 0;
    for (const auto& t : tris) vol6 += dot(t.a, cross(t.b, t.c));
    if (vol6 < 0)
        for (auto& t : tris) std::swap(t.b, t.c);
    for (const auto& t : tris)
    {
        const scalar a = 0.5 * mag(cross(t.b - t.a, t.c - t.a));
        if (!(a > 0))
            cfFatal("STEP: " + what + " produced a zero-area triangle");
    }
    return tris;
}

// ---------------------------------------------------------------- 5.748 trimmed B-spline patches
// Canonical STEP trimmed-surface bound loop: FACE_OUTER_BOUND / FACE_BOUND ->
// EDGE_LOOP -> ORIENTED_EDGE -> EDGE_CURVE -> SURFACE_CURVE(curve_3d,
// associated_geometry = PCURVE(basis_surface, curve_2d), master_representation).
// The supported subset has axis-aligned rectangular 2D trim loops whose edges
// lie on the surface's knot breaks (shared boundary stations across patches).
struct TrimRect
{
    scalar u0 = 0, u1 = 0, v0 = 0, v1 = 0;
};

struct TrimLoop
{
    bool outer = false;
    TrimRect r;
};

std::pair<scalar, scalar> parameterPoint(const Files& f, int ref,
                                         const std::string& what)
{
    const Entity& e = f.get(ref, "CARTESIAN_POINT");
    const Val& c = f.arg(e, 1);
    if (!c.isList() || c.list.size() != 2 || !c.list[0].isNum()
        || !c.list[1].isNum() || !std::isfinite(c.list[0].num)
        || !std::isfinite(c.list[1].num))
        cfFatal("STEP: " + what + " is not a valid 2D CARTESIAN_POINT");
    return {c.list[0].num, c.list[1].num};
}

// Endpoints of a 3D EDGE_CURVE geometry, validating that they lie on s(u,v).
std::pair<Vector, Vector> curve3dEnds(const Files& f, int curveId,
                                      const std::string& what)
{
    const Entity& e = f.entity(curveId);
    Vector a{0, 0, 0}, b{0, 0, 0};
    if (e.type == "LINE")
    {
        a = cartesianPoint(f, f.refArg(e, 1));
        const Entity& vec = f.get(f.refArg(e, 2), "VECTOR");
        const Vector d = direction(f, f.refArg(vec, 1));
        scalar scale = 1.0;
        if (vec.args.size() >= 3 && vec.args[2].isNum())
            scale = vec.args[2].num;
        b = a + d * scale;
    }
    else if (e.type == "B_SPLINE_CURVE_WITH_KNOTS"
             || e.type == "RATIONAL_B_SPLINE_CURVE")
    {
        const BSplineCurveData c = readBSplineCurve(f, curveId);
        a = evalBSplineCurve(c, c.knots[c.degree]);
        b = evalBSplineCurve(c, c.knots[static_cast<int>(c.ctrl.size())]);
    }
    else
        cfFatal("STEP: " + what + " 3D curve is " + e.type
                + " (expected LINE or B-spline)");
    return {a, b};
}

// Resolve one EDGE_CURVE's PCURVE segment on surfId, applying the edge and
// oriented-edge sense flags so consecutive segments form a directed loop.
std::pair<std::pair<scalar, scalar>, std::pair<scalar, scalar>>
trimEdgeSegment(const Files& f, const Val& ov, int surfId,
                const BSplineSurfaceData& s, scalar tol,
                const std::string& what)
{
    if (!ov.isRef()) cfFatal("STEP: " + what + " EDGE_LOOP holds a non-reference");
    const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
    const Val& oeOrient = f.arg(oe, 4);
    if (oeOrient.kind != Val::Enum)
        cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                + " has no orientation flag");
    const Entity& ec = f.get(f.refArg(oe, 3), "EDGE_CURVE");
    const Val& sameV = f.arg(ec, 4);
    if (sameV.kind != Val::Enum)
        cfFatal("STEP: EDGE_CURVE #" + std::to_string(f.refArg(oe, 3))
                + " has no same_sense flag");
    const int curveId = f.refArg(ec, 3);
    const Entity& curve = f.entity(curveId);
    if (curve.type != "SURFACE_CURVE")
        cfFatal("STEP: " + what + " bound edge curve #" + std::to_string(curveId)
                + " is " + curve.type
                + " (SURFACE_CURVE with PCURVE is required)");
    if (curve.args.size() != 4)
        cfFatal("STEP: SURFACE_CURVE #" + std::to_string(curveId)
                + " has an unexpected argument count");
    const Val& rep = f.arg(curve, 3);
    if (rep.kind != Val::Enum
        || (rep.word != "PCURVE_S1" && rep.word != "CURVE_3D"))
        cfFatal("STEP: SURFACE_CURVE #" + std::to_string(curveId)
                + " has an unsupported master_representation");
    const int c3d = f.refArg(curve, 1);
    const Val& assoc = f.arg(curve, 2);
    if (!assoc.isList() || assoc.list.empty())
        cfFatal("STEP: SURFACE_CURVE #" + std::to_string(curveId)
                + " has no associated_geometry");
    int pcurveId = 0;
    for (const Val& av : assoc.list)
    {
        if (!av.isRef()) continue;
        const Entity& ae = f.entity(av.ref);
        if (ae.type == "PCURVE" && ae.args.size() >= 2
            && f.refArg(ae, 1) == surfId)
        {
            pcurveId = av.ref;
            break;
        }
    }
    if (!pcurveId)
        cfFatal("STEP: SURFACE_CURVE #" + std::to_string(curveId)
                + " has no PCURVE on surface #" + std::to_string(surfId));
    const Entity& pc = f.entity(pcurveId);
    if (pc.args.size() != 3)
        cfFatal("STEP: PCURVE #" + std::to_string(pcurveId)
                + " has an unexpected argument count");
    if (f.refArg(pc, 1) != surfId)
        cfFatal("STEP: SURFACE_CURVE #" + std::to_string(curveId)
                + " has no PCURVE on surface #" + std::to_string(surfId));
    const int c2d = f.refArg(pc, 2);
    const Entity& c2 = f.entity(c2d);
    std::pair<scalar, scalar> p0{0, 0}, p1{0, 0};
    const std::string ptag = "PCURVE #" + std::to_string(pcurveId) + " curve_2d";
    if (c2.type == "LINE")
    {
        p0 = parameterPoint(f, f.refArg(c2, 1), ptag);
        const Entity& lv = f.get(f.refArg(c2, 2), "VECTOR");
        const Val& cv = f.arg(f.get(f.refArg(lv, 1), "DIRECTION"), 1);
        if (!cv.isList() || cv.list.size() != 2 || !cv.list[0].isNum()
            || !cv.list[1].isNum())
            cfFatal("STEP: " + ptag + " LINE direction is not 2D");
        p1 = {p0.first + cv.list[0].num, p0.second + cv.list[1].num};
    }
    else if (c2.type == "B_SPLINE_CURVE_WITH_KNOTS"
             || c2.type == "RATIONAL_B_SPLINE_CURVE")
    {
        const int nb = (!c2.args.empty() && c2.args[0].kind == Val::Str) ? 1 : 0;
        const Val& degV = f.arg(c2, nb + 1);
        const Val& cps = f.arg(c2, nb + 2);
        if (!degV.isNum() || degV.num != 1 || !cps.isList()
            || cps.list.size() != 2 || !cps.list[0].isRef()
            || !cps.list[1].isRef())
            cfFatal("STEP: " + ptag + " must be a LINE or degree-1 B-spline"
                    " with two control points");
        p0 = parameterPoint(f, cps.list[0].ref, ptag);
        p1 = parameterPoint(f, cps.list[1].ref, ptag);
    }
    else
        cfFatal("STEP: " + ptag + " is " + c2.type
                + " (LINE or degree-1 B-spline is required)");
    const scalar pTol = std::max(tol, 1e-7);
    if (std::abs(p1.first - p0.first) > pTol
        && std::abs(p1.second - p0.second) > pTol)
        cfFatal("STEP: " + what + " trim edge is not axis-aligned in parameter space");
    const auto ends = curve3dEnds(f, c3d,
                                  "SURFACE_CURVE #" + std::to_string(curveId));
    const scalar eTol = std::max(tol, 1e-7 * (1.0 + mag(ends.first)));
    const Vector sa = evalSurfacePoint(s, p0.first, p0.second);
    const Vector sb = evalSurfacePoint(s, p1.first, p1.second);
    if ((mag(ends.first - sa) > eTol || mag(ends.second - sb) > eTol)
        && (mag(ends.first - sb) > eTol || mag(ends.second - sa) > eTol))
        cfFatal("STEP: SURFACE_CURVE #" + std::to_string(curveId)
                + " 3D curve does not lie on the PCURVE endpoints");
    const bool flip = !sameV.isTrue() || !oeOrient.isTrue();
    if (flip) std::swap(p0, p1);
    return {p0, p1};
}

TrimLoop readTrimLoop(const Files& f, const Val& bound, bool outer,
                      int surfId, const BSplineSurfaceData& s, scalar tol,
                      const std::string& what)
{
    const Entity& be = f.get(bound.ref, outer ? "FACE_OUTER_BOUND" : "FACE_BOUND");
    const Entity& loop = f.get(f.refArg(be, 1), "EDGE_LOOP");
    std::vector<std::pair<std::pair<scalar, scalar>,
                          std::pair<scalar, scalar>>> segs;
    for (const Val& ov : f.arg(loop, 1).list)
        segs.push_back(trimEdgeSegment(f, ov, surfId, s, tol, what));
    if (segs.size() != 4)
        cfFatal("STEP: " + what + " trim loop needs 4 axis-aligned"
                " parameter-space edges");
    const scalar pTol = std::max(tol, 1e-7);
    for (std::size_t i = 0; i + 1 < segs.size(); ++i)
        if (std::abs(segs[i].second.first - segs[i + 1].first.first) > pTol
            || std::abs(segs[i].second.second - segs[i + 1].first.second) > pTol)
            cfFatal("STEP: " + what + " trim loop is not connected");
    if (std::abs(segs.back().second.first - segs.front().first.first) > pTol
        || std::abs(segs.back().second.second - segs.front().first.second) > pTol)
        cfFatal("STEP: " + what + " trim loop is not closed");
    // Collect the four distinct corner values of the rectangle.
    std::vector<scalar> uu, vv;
    for (const auto& sg : segs)
    {
        for (scalar u : {sg.first.first, sg.second.first})
            if (std::find_if(uu.begin(), uu.end(), [&](scalar x)
                             { return std::abs(x - u) <= pTol; }) == uu.end())
                uu.push_back(u);
        for (scalar v : {sg.first.second, sg.second.second})
            if (std::find_if(vv.begin(), vv.end(), [&](scalar x)
                             { return std::abs(x - v) <= pTol; }) == vv.end())
                vv.push_back(v);
    }
    if (uu.size() != 2 || vv.size() != 2)
        cfFatal("STEP: " + what + " trim loop is not an axis-aligned rectangle");
    std::sort(uu.begin(), uu.end());
    std::sort(vv.begin(), vv.end());
    const TrimRect r{uu[0], uu[1], vv[0], vv[1]};
    if (!(r.u1 - r.u0 > pTol) || !(r.v1 - r.v0 > pTol))
        cfFatal("STEP: " + what + " trim loop rectangle is degenerate");
    const std::vector<scalar> bU = surfaceBreaks(s.uKnots, s.ude, s.uCount);
    const std::vector<scalar> bV = surfaceBreaks(s.vKnots, s.vde, s.vCount);
    auto aligned = [&](scalar x, const std::vector<scalar>& br)
    {
        for (scalar y : br)
            if (std::abs(x - y) <= 1e-9 * (1.0 + std::abs(y))) return y;
        return 0.0;
    };
    auto has = [&](scalar x, const std::vector<scalar>& br)
    {
        for (scalar y : br)
            if (std::abs(x - y) <= 1e-9 * (1.0 + std::abs(y))) return true;
        return false;
    };
    if (!has(r.u0, bU) || !has(r.u1, bU) || !has(r.v0, bV) || !has(r.v1, bV))
        cfFatal("STEP: " + what
                + " trim loop boundary is not aligned with surface knot breaks");
    return TrimLoop{outer, {aligned(r.u0, bU), aligned(r.u1, bU),
                            aligned(r.v0, bV), aligned(r.v1, bV)}};
}

// Global per-surface adaptive subdivisions shared by all trimmed patch faces.
std::pair<int, int> trimmedSurfaceSubdivisions(const BSplineSurfaceData& s,
                                               scalar tol, int faceId)
{
    const std::string what =
        std::string(s.rational() ? "RATIONAL_B_SPLINE_SURFACE"
                                 : "B_SPLINE_SURFACE_WITH_KNOTS")
        + " face #" + std::to_string(faceId);
    const std::vector<scalar> bU = surfaceBreaks(s.uKnots, s.ude, s.uCount);
    const std::vector<scalar> bV = surfaceBreaks(s.vKnots, s.vde, s.vCount);
    if (bU.size() < 2 || bV.size() < 2)
        cfFatal("STEP: " + what + " has a degenerate knot domain");
    const std::size_t cap = 16384;
    int subU = 1, subV = 1;
    for (;;)
    {
        const std::size_t nU = (bU.size() - 1) * static_cast<std::size_t>(subU);
        const std::size_t nV = (bV.size() - 1) * static_cast<std::size_t>(subV);
        if (nU * nV > cap)
            cfFatal("STEP: " + what + " discretisation exceeds 16384 points at this"
                    " tolerance");
        std::vector<scalar> us, vs;
        for (std::size_t k = 0; k + 1 < bU.size(); ++k)
            for (int t = 0; t < subU; ++t)
                us.push_back(bU[k] + (bU[k + 1] - bU[k]) * static_cast<scalar>(t)
                                        / static_cast<scalar>(subU));
        for (std::size_t k = 0; k + 1 < bV.size(); ++k)
            for (int t = 0; t < subV; ++t)
                vs.push_back(bV[k] + (bV[k + 1] - bV[k]) * static_cast<scalar>(t)
                                        / static_cast<scalar>(subV));
        if (!s.uClosed) us.push_back(bU.back());
        if (!s.vClosed) vs.push_back(bV.back());
        std::vector<Vector> pts(us.size() * vs.size());
        for (std::size_t i = 0; i < us.size(); ++i)
            for (std::size_t j = 0; j < vs.size(); ++j)
                pts[i * vs.size() + j] = evalSurfacePoint(s, us[i], vs[j]);
        bool need = false;
        const scalar half = 0.5 * tol;
        for (std::size_t i = 0; i < us.size() && !need; ++i)
        {
            const std::size_t in = (i + 1 < us.size()) ? i + 1 : (s.uClosed ? 0 : i);
            const scalar ui = us[i];
            const scalar un = (i + 1 < us.size())
                              ? us[i + 1]
                              : (s.uClosed ? bU.back() : bU.back());
            const scalar um = 0.5 * (ui + un);
            for (std::size_t j = 0; j + (s.vClosed ? 0 : 1) < vs.size(); ++j)
            {
                const std::size_t jn = (j + 1 < vs.size())
                                       ? j + 1 : (s.vClosed ? 0 : j);
                const scalar vj = vs[j];
                const scalar vn = (j + 1 < vs.size()) ? vs[j + 1] : bV.back();
                const scalar vm = 0.5 * (vj + vn);
                const Vector p00 = pts[i * vs.size() + j];
                const Vector p10 = pts[in * vs.size() + j];
                const Vector p11 = pts[in * vs.size() + jn];
                const Vector p01 = pts[i * vs.size() + jn];
                if (mag(evalSurfacePoint(s, um, vm)
                        - (p00 + p10 + p11 + p01) * 0.25) > half
                    || mag(evalSurfacePoint(s, um, vj)
                           - (p00 + p10) * 0.5) > half
                    || mag(evalSurfacePoint(s, um, vn)
                           - (p01 + p11) * 0.5) > half
                    || mag(evalSurfacePoint(s, ui, vm)
                           - (p00 + p01) * 0.5) > half
                    || mag(evalSurfacePoint(s, un, vm)
                           - (p10 + p11) * 0.5) > half)
                {
                    need = true;
                    break;
                }
            }
        }
        if (!need) return {subU, subV};
        subU *= 2;
        subV *= 2;
    }
}

std::vector<scalar> patchStations(const std::vector<scalar>& breaks, int sub,
                                  bool closed, scalar lo, scalar hi)
{
    std::vector<scalar> out;
    for (std::size_t k = 0; k + 1 < breaks.size(); ++k)
    {
        if (breaks[k + 1] < lo - 1e-12 || breaks[k] > hi + 1e-12) continue;
        for (int t = 0; t < sub; ++t)
        {
            const scalar x = breaks[k]
                           + (breaks[k + 1] - breaks[k])
                                 * static_cast<scalar>(t) / static_cast<scalar>(sub);
            if (x >= lo - 1e-12 && x <= hi + 1e-12) out.push_back(x);
        }
    }
    if (!closed) out.push_back(breaks.back());
    else if (hi >= breaks.back() - 1e-12) out.push_back(breaks.back());
    // Keep stations strictly inside [lo, hi] and ensure exact endpoints.
    std::vector<scalar> r;
    for (scalar x : out)
        if (x >= lo - 1e-12 && x <= hi + 1e-12)
            r.push_back(std::max(lo, std::min(hi, x)));
    if (r.empty() || std::abs(r.front() - lo) > 1e-12) r.insert(r.begin(), lo);
    if (std::abs(r.back() - hi) > 1e-12) r.push_back(hi);
    return r;
}

std::vector<StlTriangle> tessellateTrimmedBSplineSurface(
    const BSplineSurfaceData& s, const std::vector<TrimLoop>& loops,
    bool faceSense, scalar tol, int faceId,
    const std::pair<int, int>& sub)
{
    const std::string what =
        std::string(s.rational() ? "RATIONAL_B_SPLINE_SURFACE"
                                 : "B_SPLINE_SURFACE_WITH_KNOTS")
        + " face #" + std::to_string(faceId);
    const std::vector<scalar> bU = surfaceBreaks(s.uKnots, s.ude, s.uCount);
    const std::vector<scalar> bV = surfaceBreaks(s.vKnots, s.vde, s.vCount);
    const TrimRect& out = loops[0].r;
    const std::vector<scalar> us = patchStations(bU, sub.first, s.uClosed,
                                                 out.u0, out.u1);
    const std::vector<scalar> vs = patchStations(bV, sub.second, s.vClosed,
                                                 out.v0, out.v1);
    const std::size_t nU = us.size(), nV = vs.size();
    if (nU < 2 || nV < 2)
        cfFatal("STEP: " + what + " trim region has a degenerate grid");
    std::vector<Vector> pts(nU * nV);
    for (std::size_t i = 0; i < nU; ++i)
        for (std::size_t j = 0; j < nV; ++j)
            pts[i * nV + j] = evalSurfacePoint(s, us[i], vs[j]);
    std::vector<StlTriangle> tris;
    for (std::size_t i = 0; i + 1 < nU; ++i)
    {
        const scalar um = 0.5 * (us[i] + us[i + 1]);
        for (std::size_t j = 0; j + 1 < nV; ++j)
        {
            const scalar vm = 0.5 * (vs[j] + vs[j + 1]);
            bool emit = true;
            for (std::size_t h = 1; h < loops.size(); ++h)
            {
                const TrimRect& hr = loops[h].r;
                if (um > hr.u0 && um < hr.u1 && vm > hr.v0 && vm < hr.v1)
                {
                    emit = false;
                    break;
                }
            }
            if (!emit) continue;
            const Vector a = pts[i * nV + j];
            const Vector b = pts[(i + 1) * nV + j];
            const Vector c = pts[(i + 1) * nV + j + 1];
            const Vector d = pts[i * nV + j + 1];
            // Local surface normal at the cell centre (torus normals rotate).
            const Vector pC = evalSurfacePoint(s, um, vm);
            const scalar du = (us[i + 1] - us[i]) * 1e-3;
            const scalar dv = (vs[j + 1] - vs[j]) * 1e-3;
            Vector target = cross(evalSurfacePoint(s, um + du, vm) - pC,
                                  evalSurfacePoint(s, um, vm + dv) - pC);
            if (!faceSense) target = -target;
            if (!(mag(target) > 0))
                cfFatal("STEP: " + what + " has a degenerate surface normal");
            std::array<StlTriangle, 2> quads = {
                StlTriangle{a, b, c}, StlTriangle{a, c, d}};
            for (StlTriangle tr : quads)
            {
                if (dot(cross(tr.b - tr.a, tr.c - tr.a), target) < 0)
                    std::swap(tr.b, tr.c);
                const scalar area = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                if (!(area > 0))
                    cfFatal("STEP: " + what + " produced a zero-area triangle");
                tris.push_back(tr);
            }
        }
    }
    if (tris.empty())
        cfFatal("STEP: " + what + " trim region produced no triangles");
    return tris;
}

// ---------------------------------------------------------------- 5.741 offset
Val valNum(scalar x)
{
    Val v;
    v.kind = Val::Num;
    v.num = x;
    return v;
}

Val valRef(int id)
{
    Val v;
    v.kind = Val::Ref;
    v.ref = id;
    return v;
}

Val valStr(const std::string& s)
{
    Val v;
    v.kind = Val::Str;
    v.word = s;
    return v;
}

Val valVec3(const Vector& p)
{
    Val v;
    v.kind = Val::List;
    v.list = {valNum(p.x), valNum(p.y), valNum(p.z)};
    return v;
}

// 5.741 (OFFSETSURF): resolve an OFFSET_SURFACE over an analytic basis into a
// synthetic surface entity stored in `f` (same type, shifted origin/radius),
// so the existing analytic branches tessellate it with their own checks. Only
// the five analytic bases are supported; swept/B-spline/nested bases and
// offsets that collapse a radius are refused loudly.
int resolveOffsetSurface(Files& f, int offId, int& nextId)
{
    const Entity& off = f.entity(offId);
    const int basisId = f.refArg(off, 1);
    const Val& distV = f.arg(off, 2);
    if (!distV.isNum())
        cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId)
                + " distance is not a number");
    const scalar d = distV.num;
    if (!std::isfinite(d))
        cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId)
                + " distance must be finite");
    const Entity& basis = f.entity(basisId);
    if (basis.type == "OFFSET_SURFACE")
        cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId)
                + " has an OFFSET_SURFACE basis (nested offset surfaces are not supported)");
    auto add = [&](const std::string& type, std::vector<Val> args) -> int
    {
        const int id = nextId++;
        Entity e;
        e.type = type;
        e.args = std::move(args);
        e.present = true;
        f.ents[id] = std::move(e);
        return id;
    };
    auto basisRadius = [&]() -> scalar
    {
        const Val& rv = f.arg(basis, 2);
        if (!rv.isNum())
            cfFatal("STEP: " + basis.type + " #" + std::to_string(basisId)
                    + " radius is not a number");
        return rv.num;
    };
    if (basis.type == "PLANE")
    {
        const Placement pl = placement(f, f.refArg(basis, 1));
        const Vector o = pl.o + pl.z * d;
        const int ptId = add("CARTESIAN_POINT", {valStr(""), valVec3(o)});
        const int zId = add("DIRECTION", {valStr(""), valVec3(pl.z)});
        const int xId = add("DIRECTION", {valStr(""), valVec3(pl.x)});
        const int axId = add("AXIS2_PLACEMENT_3D",
                             {valStr(""), valRef(ptId), valRef(zId), valRef(xId)});
        return add("PLANE", {valStr(""), valRef(axId)});
    }
    if (basis.type == "CYLINDRICAL_SURFACE")
    {
        const scalar r = basisRadius() + d;
        if (!(r > 0) || !std::isfinite(r))
            cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId)
                    + " collapses the basis CYLINDRICAL_SURFACE radius");
        return add("CYLINDRICAL_SURFACE",
                   {valStr(""), valRef(f.refArg(basis, 1)), valNum(r)});
    }
    if (basis.type == "CONICAL_SURFACE")
    {
        const scalar r0 = basisRadius();
        const Val& av = f.arg(basis, 3);
        if (!av.isNum())
            cfFatal("STEP: CONICAL_SURFACE #" + std::to_string(basisId)
                    + " semi-angle is not a number");
        const scalar semi = av.num;
        if (!std::isfinite(semi) || std::abs(semi) >= 1.5)
            cfFatal("STEP: CONICAL_SURFACE #" + std::to_string(basisId)
                    + " semi-angle must be finite with |angle| < 1.5 rad");
        const scalar r = r0 + d / std::cos(semi);
        if (!(r > 0) || !std::isfinite(r))
            cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId)
                    + " collapses the basis CONICAL_SURFACE base radius");
        return add("CONICAL_SURFACE",
                   {valStr(""), valRef(f.refArg(basis, 1)), valNum(r), av});
    }
    if (basis.type == "SPHERICAL_SURFACE")
    {
        const scalar r = basisRadius() + d;
        if (!(r > 0) || !std::isfinite(r))
            cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId)
                    + " collapses the basis SPHERICAL_SURFACE radius");
        return add("SPHERICAL_SURFACE",
                   {valStr(""), valRef(f.refArg(basis, 1)), valNum(r)});
    }
    if (basis.type == "TOROIDAL_SURFACE")
    {
        const Val& majorV = f.arg(basis, 2);
        const Val& minorV = f.arg(basis, 3);
        if (!majorV.isNum() || !minorV.isNum())
            cfFatal("STEP: TOROIDAL_SURFACE #" + std::to_string(basisId)
                    + " radii are not numbers");
        const scalar minor = minorV.num + d;
        if (!(minor > 0) || !std::isfinite(minor))
            cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId)
                    + " collapses the basis TOROIDAL_SURFACE minor radius");
        return add("TOROIDAL_SURFACE",
                   {valStr(""), valRef(f.refArg(basis, 1)), majorV, valNum(minor)});
    }
    cfFatal("STEP: OFFSET_SURFACE #" + std::to_string(offId) + " basis surface "
            + basis.type + " is not one of the supported analytic surfaces"
              " (PLANE/CYLINDRICAL_SURFACE/CONICAL_SURFACE/SPHERICAL_SURFACE/"
              "TOROIDAL_SURFACE)");
    return offId;
}

// ---------------------------------------------------------------- 5.749 assembly placement
RigidTransform composeRigid(const RigidTransform& a, const RigidTransform& b)
{
    if (a.identity) return b;
    if (b.identity) return a;
    RigidTransform t;
    t.identity = false;
    t.o = a.point(b.o);
    t.ex = a.dir(b.ex);
    t.ey = a.dir(b.ey);
    t.ez = a.dir(b.ez);
    return t;
}

// Transform mapping coordinates expressed in `childFrame` into coordinates
// expressed in `parentFrame`, where both AXIS2_PLACEMENT_3D frames are written
// in a common reference frame: M(v) = F_p^T (F_c v + o_c - o_p).
// parentFrame == 0 denotes the identity frame.
RigidTransform frameTransform(const Files& f, int parentFrame, int childFrame)
{
    Placement p;
    if (parentFrame != 0) p = placement(f, parentFrame);
    const Placement c = placement(f, childFrame);
    const Vector d = c.o - p.o;
    RigidTransform t;
    t.identity = false;
    t.ex = {dot(p.x, c.x), dot(p.y, c.x), dot(p.z, c.x)};
    t.ey = {dot(p.x, c.y), dot(p.y, c.y), dot(p.z, c.y)};
    t.ez = {dot(p.x, c.z), dot(p.y, c.z), dot(p.z, c.z)};
    t.o = {dot(p.x, d), dot(p.y, d), dot(p.z, d)};
    t.identity = (t.o == Vector::zero() && t.ex == Vector{1, 0, 0}
                  && t.ey == Vector{0, 1, 0} && t.ez == Vector{0, 0, 1});
    return t;
}

// Resolve the AP214/AP210 assembly chain
//   NEXT_ASSEMBLY_USAGE_OCCURRENCE -> PRODUCT_DEFINITION_SHAPE ->
//   SHAPE_DEFINITION_REPRESENTATION -> ADVANCED_BREP_SHAPE_REPRESENTATION
// plus REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION whose
// ITEM_DEFINED_TRANSFORMATION holds the parent/child AXIS2_PLACEMENT_3D frames
// into a per-solid rigid transform. When no NAUO is present the map is empty
// and all geometry stays bit-exact (identity).
std::map<int, RigidTransform> assemblyTransforms(const Files& f)
{
    std::vector<std::pair<int, int>> edges;
    for (const auto& kv : f.ents)
        if (kv.second.present && kv.second.type == "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
        {
            const Entity& e = kv.second;
            const Val& pa = f.arg(e, 3);
            const Val& ch = f.arg(e, 4);
            if (!pa.isRef() || !ch.isRef())
                cfFatal("STEP: NEXT_ASSEMBLY_USAGE_OCCURRENCE #"
                        + std::to_string(kv.first) + " has malformed product links");
            edges.push_back({pa.ref, ch.ref});
        }
    if (edges.empty()) return {};

    std::map<int, int> shapeToPd, pdToShape, shapeToRep;
    for (const auto& kv : f.ents)
    {
        if (!kv.second.present) continue;
        const Entity& e = kv.second;
        if (e.type == "PRODUCT_DEFINITION_SHAPE")
        {
            const int pd = f.refArg(e, 2);
            shapeToPd[kv.first] = pd;
            pdToShape[pd] = kv.first;
        }
        else if (e.type == "SHAPE_DEFINITION_REPRESENTATION")
            shapeToRep[f.refArg(e, 2)] = f.refArg(e, 3);
    }
    std::map<int, std::vector<int>> repSolids;
    std::map<int, int> repPlacement, solidRep;
    for (const auto& kv : f.ents)
    {
        if (!kv.second.present
            || kv.second.type != "ADVANCED_BREP_SHAPE_REPRESENTATION")
            continue;
        const Entity& e = kv.second;
        const Val& items = f.arg(e, 1);
        if (!items.isList())
            cfFatal("STEP: ADVANCED_BREP_SHAPE_REPRESENTATION #"
                    + std::to_string(kv.first) + " has malformed items");
        for (const Val& iv : items.list)
        {
            if (!iv.isRef()) continue;
            const Entity& it = f.entity(iv.ref);
            if (it.type == "MANIFOLD_SOLID_BREP")
            {
                repSolids[kv.first].push_back(iv.ref);
                solidRep[iv.ref] = kv.first;
            }
            else if (it.type == "AXIS2_PLACEMENT_3D"
                     && !repPlacement.count(kv.first))
                repPlacement[kv.first] = iv.ref;
        }
    }
    std::map<int, std::pair<int, int>> idtFrames;
    for (const auto& kv : f.ents)
    {
        if (!kv.second.present || kv.second.type != "ITEM_DEFINED_TRANSFORMATION")
            continue;
        const Entity& e = kv.second;
        const int f1 = f.refArg(e, 2), f2 = f.refArg(e, 3);
        if (f.entity(f1).type != "AXIS2_PLACEMENT_3D"
            || f.entity(f2).type != "AXIS2_PLACEMENT_3D")
            cfFatal("STEP: ITEM_DEFINED_TRANSFORMATION #"
                    + std::to_string(kv.first)
                    + " requires two AXIS2_PLACEMENT_3D frames");
        idtFrames[kv.first] = {f1, f2};
    }
    std::map<std::pair<int, int>, std::pair<int, int>> relFrames;
    for (const auto& kv : f.ents)
    {
        if (!kv.second.present
            || kv.second.type != "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
            continue;
        const Entity& e = kv.second;
        const int op = f.refArg(e, 4);
        auto it = idtFrames.find(op);
        if (it == idtFrames.end())
            cfFatal("STEP: REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION #"
                    + std::to_string(kv.first)
                    + " has no ITEM_DEFINED_TRANSFORMATION operator");
        const auto key = std::make_pair(f.refArg(e, 2), f.refArg(e, 3));
        if (relFrames.count(key) && relFrames[key] != it->second)
            cfFatal("STEP: conflicting transformations for representation #"
                    + std::to_string(key.first) + " -> #"
                    + std::to_string(key.second));
        relFrames[key] = it->second;
    }
    std::map<int, std::vector<int>> children;
    std::set<int> allNodes;
    for (const auto& ed : edges)
    {
        children[ed.first].push_back(ed.second);
        allNodes.insert(ed.first);
        allNodes.insert(ed.second);
    }
    std::vector<int> roots;
    for (int pd : allNodes)
    {
        bool isChild = false;
        for (const auto& ed : edges)
            if (ed.second == pd) { isChild = true; break; }
        if (!isChild) roots.push_back(pd);
    }
    if (roots.empty())
        cfFatal("STEP: assembly has no root product definition");
    std::map<std::pair<int, int>, RigidTransform> rel;
    for (const auto& ed : edges)
    {
        auto ps = pdToShape.find(ed.first), cs = pdToShape.find(ed.second);
        if (ps == pdToShape.end() || cs == pdToShape.end())
            cfFatal("STEP: assembly product definition #"
                    + std::to_string(ed.first) + "/#" + std::to_string(ed.second)
                    + " has no PRODUCT_DEFINITION_SHAPE");
        auto pr = shapeToRep.find(ps->second), cr = shapeToRep.find(cs->second);
        if (pr == shapeToRep.end() || cr == shapeToRep.end())
            cfFatal("STEP: assembly shape of product definition #"
                    + std::to_string(ed.first) + "/#" + std::to_string(ed.second)
                    + " has no representation");
        auto it = relFrames.find({pr->second, cr->second});
        if (it == relFrames.end())
            cfFatal("STEP: missing REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
                    " for assembly usage #" + std::to_string(ed.first) + " -> #"
                    + std::to_string(ed.second));
        rel[ed] = frameTransform(f, it->second.first, it->second.second);
    }
    std::map<int, RigidTransform> repXform;
    auto visit = [&](auto&& self, int pd, const RigidTransform& t,
                     std::set<int>& path) -> void
    {
        if (path.count(pd))
            cfFatal("STEP: assembly cycle at product definition #"
                    + std::to_string(pd));
        path.insert(pd);
        auto si = pdToShape.find(pd);
        auto ri = (si == pdToShape.end()) ? shapeToRep.end()
                                          : shapeToRep.find(si->second);
        if (ri != shapeToRep.end())
        {
            auto it = repXform.find(ri->second);
            if (it == repXform.end())
                repXform[ri->second] = t;
            else if (it->second.o != t.o || it->second.ex != t.ex
                     || it->second.ey != t.ey || it->second.ez != t.ez)
                cfFatal("STEP: representation #" + std::to_string(ri->second)
                        + " has conflicting assembly placements");
        }
        for (int ch : children[pd])
            self(self, ch, composeRigid(t, rel[{pd, ch}]), path);
        path.erase(pd);
    };
    for (int root : roots)
    {
        std::set<int> path;
        RigidTransform id;
        visit(visit, root, id, path);
    }
    std::map<int, RigidTransform> out;
    for (const auto& kv : f.ents)
    {
        if (!kv.second.present || kv.second.type != "MANIFOLD_SOLID_BREP")
            continue;
        int sid = kv.first;
        auto sr = solidRep.find(sid);
        auto rx = (sr == solidRep.end()) ? repXform.end()
                                         : repXform.find(sr->second);
        if (sr == solidRep.end() || rx == repXform.end())
            cfFatal("STEP: solid #" + std::to_string(sid)
                    + " is outside the assembly hierarchy");
        auto lp = repPlacement.find(sr->second);
        if (lp != repPlacement.end())
        {
            const Placement pl = placement(f, lp->second);
            const scalar tol = 1e-9;
            if (mag(pl.o) > tol || mag(pl.x - Vector{1, 0, 0}) > tol
                || mag(pl.z - Vector{0, 0, 1}) > tol)
                cfFatal("STEP: #" + std::to_string(sr->second)
                        + " has a non-identity representation placement"
                          " (not supported)");
        }
        out[sid] = rx->second;
    }
    return out;
}

} // namespace

BrepImportResult importStepBrep(const std::string& path, scalar tolerance)
{
    if (!(tolerance > 0) || !std::isfinite(tolerance))
        cfFatal("STEP: tolerance must be finite and > 0");
    Files f;
    parseStep(path, f);
    int nextSynthetic = f.ents.empty() ? 1 : (f.ents.rbegin()->first + 1);

    BrepImportResult res;
    // unique welded points for the report
    std::map<std::tuple<long long, long long, long long>, int> grid;
    bool first = true;
    auto addPoint = [&](const Vector& p)
    {
        if (first)
        {
            res.bboxMin = p;
            res.bboxMax = p;
            first = false;
        }
        res.bboxMin = {std::min(res.bboxMin.x, p.x), std::min(res.bboxMin.y, p.y),
                       std::min(res.bboxMin.z, p.z)};
        res.bboxMax = {std::max(res.bboxMax.x, p.x), std::max(res.bboxMax.y, p.y),
                       std::max(res.bboxMax.z, p.z)};
        const auto key = std::make_tuple(static_cast<long long>(std::llround(p.x / tolerance)),
                                         static_cast<long long>(std::llround(p.y / tolerance)),
                                         static_cast<long long>(std::llround(p.z / tolerance)));
        if (grid.emplace(key, 0).second) ++res.points;
    };

    // Refuse unsupported entity types that show up in a typical B-rep: a
    // curved surface or curve would otherwise be read as if it were planar.
    static const std::set<std::string> refused = {
        "B_SPLINE_SURFACE",
        "ELLIPSE", "B_SPLINE_CURVE",
        "POLYLINE", "TRIMMED_CURVE", "COMPOSITE_CURVE",
        "OPEN_SHELL", "SHELL_BASED_SURFACE_MODEL", "FACETED_BREP",
        "FACETED_BREP_SHAPE_REPRESENTATION", "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
    };
    for (const auto& kv : f.ents)
    {
        if (!kv.second.present) continue;
        if (refused.count(kv.second.type))
            cfFatal("STEP: entity #" + std::to_string(kv.first) + " (" + kv.second.type
                    + ") is outside the planar-facet subset (not supported)");
    }

    std::vector<int> solids;
    for (const auto& kv : f.ents)
        if (kv.second.present && kv.second.type == "MANIFOLD_SOLID_BREP")
            solids.push_back(kv.first);
    if (solids.empty())
        cfFatal("STEP: no MANIFOLD_SOLID_BREP solid found");

    std::set<int> seenEdges;
    std::set<int> seenVertices;
    std::map<int, std::pair<int, int>> trimSubs;  // 5.748: per-surface global subdivisions
    const scalar areaEps = 1e-24;
    const std::map<int, RigidTransform> asmXform = assemblyTransforms(f);
    const RigidTransform identity;

    for (int sid : solids)
    {
        auto xit = asmXform.find(sid);
        f.active = (xit == asmXform.end()) ? &identity : &xit->second;
        if (f.active && !f.active->identity) ++res.placedSolids;
        const Entity& solid = f.get(sid, "MANIFOLD_SOLID_BREP");
        const int shellId = f.refArg(solid, 1);
        const Entity& shell = f.get(shellId, "CLOSED_SHELL");
        const Val& faces = f.arg(shell, 1);
        if (!faces.isList() || faces.list.empty())
            cfFatal("STEP: CLOSED_SHELL #" + std::to_string(shellId) + " has no faces");
        ++res.solids;
        for (const Val& fv : faces.list)
        {
            if (!fv.isRef()) cfFatal("STEP: CLOSED_SHELL face list holds a non-reference");
            const int faceId = fv.ref;
            const Entity& face = f.get(faceId, "ADVANCED_FACE");
            const Val& bounds = f.arg(face, 1);
            const Val& surfV = f.arg(face, 2);
            const Val& senseV = f.arg(face, 3);
            if (!surfV.isRef()) cfFatal("STEP: ADVANCED_FACE #" + std::to_string(faceId)
                                        + " has no surface");
            int surfId = surfV.ref;
            if (f.entity(surfId).type == "OFFSET_SURFACE")
            {
                surfId = resolveOffsetSurface(f, surfId, nextSynthetic);
                ++res.offsetFaces;
            }
            const Entity& surf = f.entity(surfId);
            if (senseV.kind != Val::Enum)
                cfFatal("STEP: ADVANCED_FACE #" + std::to_string(faceId)
                        + " has no orientation flag");
            const bool faceSense = senseV.isTrue();
            if (surf.type == "B_SPLINE_SURFACE_WITH_KNOTS"
                || surf.type == "RATIONAL_B_SPLINE_SURFACE")
            {
                if (!bounds.isList())
                    cfFatal("STEP: " + surf.type + " face #"
                            + std::to_string(faceId) + " has malformed bounds");
                const BSplineSurfaceData ss = readBSplineSurface(f, surfId);
                if (!bounds.list.empty())
                {
                    // 5.748 (BSTRIM): trimmed rectangular parameter patches via
                    // FACE_OUTER_BOUND / FACE_BOUND -> EDGE_LOOP -> SURFACE_CURVE
                    // -> PCURVE; shared global subdivisions keep seams aligned.
                    const std::string what = surf.type + " face #"
                                           + std::to_string(faceId);
                    for (const Val& bv : bounds.list)
                    {
                        if (!bv.isRef()
                            || (f.entity(bv.ref).type != "FACE_OUTER_BOUND"
                                && f.entity(bv.ref).type != "FACE_BOUND"))
                            cfFatal("STEP: " + surf.type + " face #"
                                    + std::to_string(faceId)
                                    + " carries bounds; only bound-free closed"
                                      " b-spline surfaces are supported");
                    }
                    std::vector<TrimLoop> loops;
                    for (std::size_t bi = 0; bi < bounds.list.size(); ++bi)
                    {
                        const Val& bv = bounds.list[bi];
                        if (!bv.isRef())
                            cfFatal("STEP: " + what + " bound is not a reference");
                        const Entity& be = f.entity(bv.ref);
                        if (be.type != (bi == 0 ? "FACE_OUTER_BOUND" : "FACE_BOUND"))
                            cfFatal("STEP: " + what + " bound #"
                                    + std::to_string(bv.ref) + " is " + be.type
                                    + (bi == 0 ? " (FACE_OUTER_BOUND is required)"
                                               : " (FACE_BOUND is required)"));
                        loops.push_back(readTrimLoop(f, bv, bi == 0, surfId, ss,
                                                     tolerance, what));
                    }
                    const TrimRect& o = loops[0].r;
                    for (std::size_t h = 1; h < loops.size(); ++h)
                    {
                        const TrimRect& r = loops[h].r;
                        if (!(r.u0 > o.u0 && r.u1 < o.u1 && r.v0 > o.v0
                              && r.v1 < o.v1))
                            cfFatal("STEP: " + what
                                    + " inner trim loop lies outside its outer loop");
                        for (std::size_t k = 1; k < h; ++k)
                        {
                            const TrimRect& q = loops[k].r;
                            if (r.u0 < q.u1 && q.u0 < r.u1
                                && r.v0 < q.v1 && q.v0 < r.v1)
                                cfFatal("STEP: " + what
                                        + " inner trim loops overlap");
                        }
                    }
                    auto sit = trimSubs.find(surfId);
                    if (sit == trimSubs.end())
                        sit = trimSubs.emplace(
                            surfId, trimmedSurfaceSubdivisions(ss, tolerance, faceId))
                                  .first;
                    const auto tris = tessellateTrimmedBSplineSurface(
                        ss, loops, faceSense, tolerance, faceId, sit->second);
                    for (const auto& t : tris)
                    {
                        const scalar a = 0.5 * mag(cross(t.b - t.a, t.c - t.a));
                        res.tris.push_back(t);
                        res.area += a;
                        addPoint(t.a);
                        addPoint(t.b);
                        addPoint(t.c);
                    }
                    ++res.splineSurfaces;
                    ++res.trimmedFaces;
                    ++res.faces;
                    continue;
                }
                scalar cscale = 0;
                for (const Vector& c : ss.ctrl) cscale = std::max(cscale, mag(c));
                const scalar seamTol = std::max(tolerance, 1e-7 * (1.0 + cscale));
                // 5.747 (BSPOLE): u periodic + v clamped with coincident pole
                // rows is a spherical/polar closure; u+v periodic is a torus-like
                // closed surface (5.744/5.745); anything else stays refused.
                const int nvP = ss.vCount - 1;
                auto poleColumn = [&](int j)
                {
                    const Vector p = ss.ctrl[j];
                    for (int i = 1; i < ss.uCount; ++i)
                        if (mag(ss.ctrl[static_cast<std::size_t>(i) * ss.vCount + j]
                                - p) > seamTol)
                            return false;
                    return true;
                };
                const bool poleN = poleColumn(0);
                const bool poleS = poleColumn(nvP);
                const bool pole = ss.uClosed && !ss.vClosed && poleN && poleS;
                if (!pole && (!ss.uClosed || !ss.vClosed))
                {
                    if (ss.uClosed && !ss.vClosed && (poleN || poleS))
                        cfFatal("STEP: " + surf.type + " #"
                                + std::to_string(surfId)
                                + " pole control row does not collapse to a"
                                  " single point");
                    cfFatal("STEP: " + surf.type + " #"
                            + std::to_string(surfId)
                            + " is not closed in both parameter directions");
                }
                const int nu = ss.uCount - 1;
                const int nv = ss.vCount - 1;
                for (int j = 0; j < ss.vCount; ++j)
                    if (mag(ss.ctrl[j]
                            - ss.ctrl[static_cast<std::size_t>(nu) * ss.vCount + j])
                        > seamTol)
                        cfFatal("STEP: " + surf.type + " #"
                                + std::to_string(surfId)
                                + " closed u seam control points do not coincide");
                if (ss.rational())
                {
                    for (int j = 0; j < ss.vCount; ++j)
                    {
                        const scalar wa = ss.weights[j];
                        const scalar wb =
                            ss.weights[static_cast<std::size_t>(nu) * ss.vCount + j];
                        if (std::abs(wa - wb) > 1e-9 * (1.0 + std::max(wa, wb)))
                            cfFatal("STEP: " + surf.type + " #"
                                    + std::to_string(surfId)
                                    + " closed u seam weights do not coincide");
                    }
                }
                std::vector<StlTriangle> tris;
                if (pole)
                {
                    const int vClamp = ss.vde + 1;
                    if (std::count(ss.vKnots.begin(), ss.vKnots.end(),
                                   ss.vKnots.front()) != vClamp
                        || std::count(ss.vKnots.begin(), ss.vKnots.end(),
                                      ss.vKnots.back()) != vClamp)
                        cfFatal("STEP: " + surf.type + " #"
                                + std::to_string(surfId)
                                + " pole end knots are not clamped");
                    const Vector north = ss.ctrl[0];
                    const Vector south =
                        ss.ctrl[static_cast<std::size_t>(nu) * ss.vCount + nv];
                    if (!(mag(north - south) > seamTol))
                        cfFatal("STEP: " + surf.type + " #"
                                + std::to_string(surfId)
                                + " pole points coincide");
                    for (int i = 0; i < ss.uCount; ++i)
                    {
                        const std::size_t row = static_cast<std::size_t>(i) * ss.vCount;
                        const Vector a = ss.ctrl[row];
                        const Vector b = ss.ctrl[row + nv];
                        if (mag(a - north) > seamTol || mag(b - south) > seamTol)
                            cfFatal("STEP: " + surf.type + " #"
                                    + std::to_string(surfId)
                                    + " pole control row does not collapse to a"
                                      " single point");
                        if (i != 0 && i != nu)
                        {
                            bool degenerate = true;
                            for (int j = 0; j < ss.vCount; ++j)
                                if (mag(ss.ctrl[row + j] - a) > seamTol)
                                {
                                    degenerate = false;
                                    break;
                                }
                            if (degenerate)
                                cfFatal("STEP: " + surf.type + " #"
                                        + std::to_string(surfId)
                                        + " interior control row collapses to a pole");
                        }
                    }
                    for (int j = 1; j < nv; ++j)
                    {
                        bool degenerate = true;
                        for (int i = 1; i < ss.uCount; ++i)
                            if (mag(ss.ctrl[static_cast<std::size_t>(i) * ss.vCount + j]
                                    - ss.ctrl[j]) > seamTol)
                            {
                                degenerate = false;
                                break;
                            }
                        if (degenerate)
                            cfFatal("STEP: " + surf.type + " #"
                                    + std::to_string(surfId)
                                    + " interior control row collapses to a pole");
                    }
                    tris = tessellatePoleBSplineSurface(ss, tolerance, faceId);
                }
                else
                {
                    for (int i = 0; i < ss.uCount; ++i)
                        if (mag(ss.ctrl[static_cast<std::size_t>(i) * ss.vCount]
                                - ss.ctrl[static_cast<std::size_t>(i) * ss.vCount + nv])
                            > seamTol)
                            cfFatal("STEP: " + surf.type + " #"
                                    + std::to_string(surfId)
                                    + " closed v seam control points do not coincide");
                    if (ss.rational())
                    {
                        for (int i = 0; i < ss.uCount; ++i)
                        {
                            const std::size_t row =
                                static_cast<std::size_t>(i) * ss.vCount;
                            const scalar wa = ss.weights[row];
                            const scalar wb = ss.weights[row + nv];
                            if (std::abs(wa - wb) > 1e-9 * (1.0 + std::max(wa, wb)))
                                cfFatal("STEP: " + surf.type + " #"
                                        + std::to_string(surfId)
                                        + " closed v seam weights do not coincide");
                        }
                    }
                    tris = tessellateClosedBSplineSurface(ss, tolerance, faceId);
                }
                for (const auto& t : tris)
                {
                    const scalar a = 0.5 * mag(cross(t.b - t.a, t.c - t.a));
                    res.tris.push_back(t);
                    res.area += a;
                    addPoint(t.a);
                    addPoint(t.b);
                    addPoint(t.c);
                }
                ++res.splineSurfaces;
                ++res.faces;
                continue;
            }
            if (surf.type == "TOROIDAL_SURFACE"
                && (!bounds.isList() || !bounds.list.empty()))
                cfFatal("STEP: TOROIDAL_SURFACE face #" + std::to_string(faceId)
                        + " carries bounds; only bound-free closed toroidal faces are supported");
            if ((surf.type == "SPHERICAL_SURFACE" || surf.type == "TOROIDAL_SURFACE")
                && bounds.isList() && bounds.list.empty())
            {
                const bool isSphere = surf.type == "SPHERICAL_SURFACE";
                const Placement pl = placement(f, f.refArg(surf, 1));
                const Val& rv = f.arg(surf, 2);
                if (!rv.isNum()) cfFatal("STEP: " + surf.type + " #"
                                         + std::to_string(surfV.ref)
                                         + " radius is not a number");
                const scalar R = rv.num;
                if (!(R > 0) || !std::isfinite(R))
                    cfFatal("STEP: " + surf.type + " #" + std::to_string(surfV.ref)
                            + " radius must be positive and finite");
                auto emit = [&](Vector a, Vector b, Vector c, const char* what)
                {
                    Vector nrm = cross(b - a, c - a);
                    if (!(mag(nrm) > 0))
                        cfFatal(std::string("STEP: ") + what + " face #"
                                + std::to_string(faceId) + " produced a zero-area triangle");
                    if (!faceSense) std::swap(b, c);
                    const scalar aarea = 0.5 * mag(cross(b - a, c - a));
                    if (!(aarea > 0))
                        cfFatal(std::string("STEP: ") + what + " face #"
                                + std::to_string(faceId) + " produced a zero-area triangle");
                    res.tris.push_back(StlTriangle{a, b, c});
                    res.area += aarea;
                    addPoint(a); addPoint(b); addPoint(c);
                };
                if (isSphere)
                {
                    const scalar twoPi = 2.0 * 3.14159265358979323846;
                    const scalar thetaMax = (tolerance / R < 2.0)
                        ? 2.0 * std::acos(std::max(-1.0, 1.0 - tolerance / R))
                        : 2.0;
                    const scalar dth = (thetaMax > 0) ? thetaMax : 0.1;
                    const int nLat = std::max(2, std::min(4096,
                                         static_cast<int>(std::ceil(3.14159265358979323846 / dth))));
                    const int nLon = std::max(3, std::min(4096,
                                         static_cast<int>(std::ceil(twoPi / dth))));
                    auto pt = [&](scalar th, scalar ph)
                    {
                        return pl.o + pl.z * (R * std::cos(th))
                             + pl.x * (R * std::sin(th) * std::cos(ph))
                             + pl.y * (R * std::sin(th) * std::sin(ph));
                    };
                    std::vector<std::vector<Vector>> ring(nLat - 1);
                    for (int i = 1; i < nLat; ++i)
                    {
                        const scalar th = 3.14159265358979323846
                                          * static_cast<scalar>(i) / nLat;
                        ring[i - 1].reserve(nLon);
                        for (int j = 0; j < nLon; ++j)
                            ring[i - 1].push_back(pt(th, twoPi * j / nLon));
                    }
                    auto orient = [&](Vector& a, Vector& b, Vector& c)
                    {
                        const Vector cen = (a + b + c) / 3.0;
                        const Vector nrm = cross(b - a, c - a);
                        if (dot(nrm, cen - pl.o) < 0) std::swap(b, c);
                    };
                    const Vector north = pl.o + pl.z * R;
                    const Vector south = pl.o - pl.z * R;
                    for (int j = 0; j < nLon; ++j)
                    {
                        Vector a = north, b = ring[0][j], c = ring[0][(j + 1) % nLon];
                        orient(a, b, c); emit(a, b, c, "SPHERICAL_SURFACE");
                        a = south; b = ring[nLat - 2][j]; c = ring[nLat - 2][(j + 1) % nLon];
                        orient(a, b, c); emit(a, b, c, "SPHERICAL_SURFACE");
                    }
                    for (int i = 0; i + 1 < nLat - 1; ++i)
                    {
                        for (int j = 0; j < nLon; ++j)
                        {
                            const int jn = (j + 1) % nLon;
                            Vector a = ring[i][j], b = ring[i + 1][j], c = ring[i + 1][jn];
                            orient(a, b, c); emit(a, b, c, "SPHERICAL_SURFACE");
                            a = ring[i][j]; b = ring[i + 1][jn]; c = ring[i][jn];
                            orient(a, b, c); emit(a, b, c, "SPHERICAL_SURFACE");
                        }
                    }
                    ++res.sphericalFaces;
                }
                else
                {
                    const Val& mv = f.arg(surf, 3);
                    if (!mv.isNum()) cfFatal("STEP: TOROIDAL_SURFACE #"
                                             + std::to_string(surfV.ref)
                                             + " minor radius is not a number");
                    const scalar r = mv.num;
                    if (!(r > 0) || !std::isfinite(r) || !(R > r))
                        cfFatal("STEP: TOROIDAL_SURFACE #" + std::to_string(surfV.ref)
                                + " needs finite major_radius > minor_radius > 0");
                    const scalar twoPi = 2.0 * 3.14159265358979323846;
                    const int nMajor = std::max(3, std::min(4096,
                        arcSegments(R + r, tolerance, twoPi)));
                    const int nMinor = std::max(3, std::min(4096,
                        arcSegments(r, tolerance, twoPi)));
                    auto pt = [&](int i, int j)
                    {
                        const scalar u = twoPi * i / nMajor;
                        const scalar v = twoPi * j / nMinor;
                        const Vector er = pl.x * std::cos(u) + pl.y * std::sin(u);
                        const Vector c = pl.o + er * R;
                        return c + er * (r * std::cos(v)) + pl.z * (r * std::sin(v));
                    };
                    for (int i = 0; i < nMajor; ++i)
                    {
                        for (int j = 0; j < nMinor; ++j)
                        {
                            const int in = (i + 1) % nMajor;
                            const int jn = (j + 1) % nMinor;
                            emit(pt(i, j), pt(in, j), pt(in, jn), "TOROIDAL_SURFACE");
                            emit(pt(i, j), pt(in, jn), pt(i, jn), "TOROIDAL_SURFACE");
                        }
                    }
                    ++res.toroidalFaces;
                }
                ++res.faces;
                continue;
            }
            if (!bounds.isList() || bounds.list.empty())
                cfFatal("STEP: ADVANCED_FACE #" + std::to_string(faceId)
                        + " has no bound");
            if (surf.type != "PLANE"
                && !(surf.type == "SPHERICAL_SURFACE" && bounds.list.size() <= 2)
                && bounds.list.size() != 1)
                cfFatal("STEP: ADVANCED_FACE #" + std::to_string(faceId)
                        + " inner bounds/holes are only supported on PLANE/SPHERICAL faces");
            const Val& bv = bounds.list[0];
            if (!bv.isRef()) cfFatal("STEP: ADVANCED_FACE bound is not a reference");
            const Entity& bound = f.get(bv.ref, "FACE_OUTER_BOUND");
            const Val& orientV = f.arg(bound, 2);
            const bool boundOrient = orientV.kind == Val::Enum ? orientV.isTrue() : true;
            const Entity& loop = f.get(f.refArg(bound, 1), "EDGE_LOOP");
            const Val& oeList = f.arg(loop, 1);
            if (!oeList.isList() || oeList.list.empty())
                cfFatal("STEP: EDGE_LOOP of face #" + std::to_string(faceId)
                        + " has no oriented edges");

            if (surf.type == "PLANE")
            {
                const Placement pl = placement(f, f.refArg(surf, 1));
                auto parseLoop = [&](const Val& oeListArg) -> std::vector<Vector>
                {
                    std::vector<Vector> pts;
                    Vector last;
                    bool haveLast = false;
                for (const Val& ov : oeListArg.list)
                {
                    if (!ov.isRef()) cfFatal("STEP: EDGE_LOOP holds a non-reference");
                    const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
                    const int ecId = f.refArg(oe, 3);
                    const Val& oeOrient = f.arg(oe, 4);
                    if (oeOrient.kind != Val::Enum)
                        cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                                + " has no orientation flag");
                    const Entity& ec = f.get(ecId, "EDGE_CURVE");
                    const int v1 = f.refArg(ec, 1);
                    const int v2 = f.refArg(ec, 2);
                    const int curveId = f.refArg(ec, 3);
                    const Entity& curve = f.entity(curveId);
                    const Val& sameV = f.arg(ec, 4);
                    if (sameV.kind != Val::Enum)
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                + " has no same_sense flag");
                    const bool same = sameV.isTrue();
                    const bool forward = oeOrient.isTrue();
                    seenEdges.insert(ecId);
                    seenVertices.insert(v1);
                    seenVertices.insert(v2);
                    if (curve.type == "LINE")
                    {
                        const Vector lp = cartesianPoint(f, f.refArg(curve, 1));
                        const Entity& vecE = f.get(f.refArg(curve, 2), "VECTOR");
                        const Vector ld = direction(f, f.refArg(vecE, 1)) * f.arg(vecE, 2).num;
                        if (!(mag(ld) > 0)) cfFatal("STEP: LINE #" + std::to_string(curveId) + " has zero length direction");
                        const Vector a = vertexPoint(f, v1);
                        const Vector b = vertexPoint(f, v2);
                        const Vector dx = b - a;
                        const scalar len = mag(dx);
                        if (!(len > 0))
                            cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId) + " has zero length");
                        const scalar sinAng = mag(cross(dx, ld)) / (len * mag(ld));
                        if (sinAng > 1e-6)
                            cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                    + " endpoints do not lie along its LINE");
                        const scalar offA = mag(cross(a - lp, ld)) / mag(ld);
                        const scalar offB = mag(cross(b - lp, ld)) / mag(ld);
                        if (offA > std::max(tolerance, 1e-7 * (len + mag(lp - a)))
                            || offB > std::max(tolerance, 1e-7 * (len + mag(lp - b))))
                            cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                    + " is not on its LINE");
                        const Vector p0 = forward ? a : b;
                        const Vector p1 = forward ? b : a;
                        if (haveLast && mag(last - p0) > std::max(tolerance, 1e-9))
                            cfFatal("STEP: loop of face #" + std::to_string(faceId)
                                    + " is not connected (edge start does not meet previous edge end)");
                        if (pts.empty() || mag(pts.back() - p0) > tolerance) pts.push_back(p0);
                        if (mag(pts.back() - p1) > tolerance) pts.push_back(p1);
                        last = p1;
                        haveLast = true;
                    }
                    else if (curve.type == "CIRCLE")
                    {
                        const CircleGeometry g = readCircle(f, curveId);
                        ++res.circleEdges;
                        const Vector va = vertexPoint(f, v1);
                        const Vector vb = vertexPoint(f, v2);
                        for (const Vector& v : {va, vb})
                        {
                            const Vector rel = v - g.pl.o;
                            const scalar radErr = std::abs(mag(rel) - g.radius);
                            const scalar planeErr = std::abs(dot(rel, g.pl.z));
                            if (radErr > std::max(tolerance, 1e-7 * g.radius)
                                || planeErr > std::max(tolerance, 1e-7 * g.radius))
                                cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                        + " vertex is not on the circle");
                        }
                        const Vector pStart = forward ? va : vb;
                        const Vector pEnd = forward ? vb : va;
                        const Vector rs = pStart - g.pl.o;
                        const Vector re = pEnd - g.pl.o;
                        const scalar theta0 = std::atan2(dot(rs, g.pl.y), dot(rs, g.pl.x));
                        const scalar theta1 = std::atan2(dot(re, g.pl.y), dot(re, g.pl.x));
                        const scalar dir = (same ? 1.0 : -1.0) * (forward ? 1.0 : -1.0);
                        const scalar twoPi = 2.0 * 3.14159265358979323846;
                        scalar delta = twoPi;
                        if (v1 != v2)
                        {
                            const scalar raw = dir * (theta1 - theta0);
                            delta = raw - twoPi * std::floor(raw / twoPi);
                            if (delta < 1e-12) delta += twoPi;
                        }
                        if (haveLast && mag(last - pStart) > std::max(tolerance, 1e-9))
                            cfFatal("STEP: loop of face #" + std::to_string(faceId)
                                    + " is not connected (edge start does not meet previous edge end)");
                        const int n = arcSegments(g.radius, tolerance, delta);
                        for (int k = 0; k <= n; ++k)
                        {
                            const scalar th = theta0 + dir * delta
                                              * static_cast<scalar>(k) / static_cast<scalar>(n);
                            const Vector p = g.pl.o + g.pl.x * (g.radius * std::cos(th))
                                          + g.pl.y * (g.radius * std::sin(th));
                            if (pts.empty() || mag(pts.back() - p) > tolerance) pts.push_back(p);
                        }
                        last = pEnd;
                        haveLast = true;
                    }
                    else if (curve.type == "B_SPLINE_CURVE_WITH_KNOTS"
                             || curve.type == "RATIONAL_B_SPLINE_CURVE")
                    {
                        // 5.742/5.743 (BSPLINE/NURBS): planar B-spline edge
                        // (rational or non-rational), sampled in the edge's
                        // traversal direction with the same chord-height
                        // tolerance as circular arcs.
                        const BSplineCurveData bc = readBSplineCurve(f, curveId);
                        ++res.splineEdges;
                        const int bLast = static_cast<int>(bc.ctrl.size()) - 1;
                        const Vector cStart = evalBSplineCurve(bc, bc.knots[bc.degree]);
                        const Vector cEnd = evalBSplineCurve(bc, bc.knots[bLast + 1]);
                        const Vector va = vertexPoint(f, v1);
                        const Vector vb = vertexPoint(f, v2);
                        const scalar scale = 1.0 + mag(cStart) + mag(cEnd);
                        const scalar vtol = std::max(tolerance, 1e-7 * scale);
                        const Vector eStart = same ? va : vb;
                        const Vector eEnd = same ? vb : va;
                        if (mag(eStart - cStart) > vtol || mag(eEnd - cEnd) > vtol)
                            cfFatal("STEP: " + curve.type + " #"
                                    + std::to_string(curveId)
                                    + " vertex is not on its curve endpoint");
                        const Vector pStart = forward ? va : vb;
                        const Vector pEnd = forward ? vb : va;
                        if (haveLast && mag(last - pStart) > std::max(tolerance, 1e-9))
                            cfFatal("STEP: loop of face #" + std::to_string(faceId)
                                    + " is not connected (edge start does not meet"
                                      " previous edge end)");
                        const std::vector<Vector> samp = sampleBSpline(bc, tolerance);
                        const bool increasing = (same == forward);
                        for (std::size_t k = 0; k < samp.size(); ++k)
                        {
                            const Vector& p = increasing ? samp[k]
                                                         : samp[samp.size() - 1 - k];
                            if (pts.empty() || mag(pts.back() - p) > tolerance)
                                pts.push_back(p);
                        }
                        last = pEnd;
                        haveLast = true;
                    }
                    else
                    {
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId) + " on " + curve.type
                                + " is outside the supported LINE/CIRCLE/B-spline"
                                  " edge subset");
                    }
                }
                // remove closing duplicate and consecutive duplicates
                {
                    std::vector<Vector> clean;
                    for (const auto& p : pts)
                    {
                        if (!clean.empty() && mag(clean.back() - p) <= tolerance) continue;
                        clean.push_back(p);
                    }
                    if (clean.size() > 1 && mag(clean.front() - clean.back()) <= tolerance)
                        clean.pop_back();
                    else if (clean.size() > 1 && mag(clean.front() - clean.back()) > 1e-9)
                        cfFatal("STEP: loop of face #" + std::to_string(faceId) + " is not closed");
                    pts.swap(clean);
                }
                if (pts.size() < 3)
                    cfFatal("STEP: face #" + std::to_string(faceId) + " loop has fewer than 3 distinct vertices");
                    return pts;
                };
                auto parseAndProject = [&](const Val& boundVal,
                                           std::vector<Vector>& pts,
                                           std::vector<V2>& uv)
                {
                    if (!boundVal.isRef())
                        cfFatal("STEP: ADVANCED_FACE inner bound is not a reference");
                    const Entity& bnd = f.entity(boundVal.ref);
                    if (bnd.type != "FACE_INNER_BOUND" && bnd.type != "FACE_BOUND")
                        cfFatal("STEP: ADVANCED_FACE #" + std::to_string(faceId)
                                + " second bound #" + std::to_string(boundVal.ref)
                                + " is not FACE_INNER_BOUND");
                    const Entity& lp = f.get(f.refArg(bnd, 1), "EDGE_LOOP");
                    const Val& oes = f.arg(lp, 1);
                    if (!oes.isList() || oes.list.empty())
                        cfFatal("STEP: EDGE_LOOP of face #" + std::to_string(faceId)
                                + " inner bound has no oriented edges");
                    pts = parseLoop(oes);
                    if (pts.size() < 3)
                        cfFatal("STEP: face #" + std::to_string(faceId)
                                + " inner loop has fewer than 3 distinct vertices");
                    uv.clear();
                    uv.reserve(pts.size());
                    for (const auto& p : pts)
                    {
                        const Vector d = p - pl.o;
                        const scalar dz = dot(d, pl.z);
                        if (std::abs(dz) > std::max(tolerance, 1e-7 * (mag(d) + 1.0)))
                            cfFatal("STEP: face #" + std::to_string(faceId)
                                    + " inner-bound vertex is off its PLANE by "
                                    + std::to_string(dz));
                        uv.push_back({dot(d, pl.x), dot(d, pl.y)});
                    }
                };
                std::vector<Vector> pts = parseLoop(oeList);
                if (pts.size() < 3)
                    cfFatal("STEP: face #" + std::to_string(faceId)
                            + " loop has fewer than 3 distinct vertices");
                // project to the plane, check planarity
                std::vector<V2> uv;
                uv.reserve(pts.size());
                for (const auto& p : pts)
                {
                    const Vector d = p - pl.o;
                    const scalar dz = dot(d, pl.z);
                    if (std::abs(dz) > std::max(tolerance, 1e-7 * (mag(d) + 1.0)))
                        cfFatal("STEP: face #" + std::to_string(faceId)
                                + " vertex is off its PLANE by " + std::to_string(dz));
                    uv.push_back({dot(d, pl.x), dot(d, pl.y)});
                }
                auto signedArea = [](const std::vector<V2>& loopUv)
                {
                    scalar a = 0;
                    for (std::size_t k = 0; k < loopUv.size(); ++k)
                    {
                        const V2& p = loopUv[k];
                        const V2& q = loopUv[(k + 1) % loopUv.size()];
                        a += p.u * q.v - q.u * p.v;
                    }
                    return 0.5 * a;
                };
                const scalar sarea = signedArea(uv);
                const bool boundFlipped = boundOrient == false;
                if (std::abs(sarea) <= 1e-18)
                    cfFatal("STEP: face #" + std::to_string(faceId)
                            + " is degenerate (zero area)");
                bool reversed = false;
                if (sarea < 0)
                {
                    std::reverse(uv.begin(), uv.end());
                    std::reverse(pts.begin(), pts.end());
                    reversed = true;
                }
                bool alongZ = !reversed;
                if (boundFlipped) alongZ = !alongZ;
                const Vector n = (alongZ == faceSense) ? pl.z : (pl.z * -1.0);

                std::vector<std::vector<int>> holeIds;
                std::vector<Vector> allPts = pts;
                std::vector<V2> allUv = uv;
                std::vector<int> outerIds(pts.size());
                for (std::size_t k = 0; k < pts.size(); ++k)
                    outerIds[k] = static_cast<int>(k);
                for (std::size_t bi = 1; bi < bounds.list.size(); ++bi)
                {
                    std::vector<Vector> hpts;
                    std::vector<V2> huv;
                    parseAndProject(bounds.list[bi], hpts, huv);
                    const scalar ha = signedArea(huv);
                    if (std::abs(ha) <= 1e-18)
                        cfFatal("STEP: face #" + std::to_string(faceId)
                                + " inner loop is degenerate (zero area)");
                    // normalise holes to clockwise so the bridged loop stays CCW
                    if (ha > 0)
                    {
                        std::reverse(hpts.begin(), hpts.end());
                        std::reverse(huv.begin(), huv.end());
                    }
                    std::vector<int> hids;
                    for (std::size_t k = 0; k < hpts.size(); ++k)
                    {
                        const V2& v = huv[k];
                        if (!pointInLoop(v, allUv, outerIds))
                            cfFatal("STEP: face #" + std::to_string(faceId)
                                    + " inner loop lies outside its outer loop");
                        for (const auto& prev : holeIds)
                            if (pointInLoop(v, allUv, prev))
                                cfFatal("STEP: face #" + std::to_string(faceId)
                                        + " inner loops overlap");
                        const int gid = static_cast<int>(allPts.size());
                        allPts.push_back(hpts[k]);
                        allUv.push_back(huv[k]);
                        hids.push_back(gid);
                    }
                    holeIds.push_back(hids);
                }

                if (holeIds.empty())
                {
                    const auto tris = earClip(uv, areaEps, "face");
                    for (const auto& t : tris)
                    {
                        StlTriangle tr{pts[t[0]], pts[t[1]], pts[t[2]]};
                        const Vector nn = cross(tr.b - tr.a, tr.c - tr.a);
                        if (dot(nn, n) < 0) std::swap(tr.b, tr.c);
                        const scalar a = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                        if (!(a > 0)) cfFatal("STEP: face #" + std::to_string(faceId) + " produced a zero-area triangle");
                        res.tris.push_back(tr);
                        res.area += a;
                        addPoint(tr.a);
                        addPoint(tr.b);
                        addPoint(tr.c);
                    }
                }
                else
                {
                    const std::vector<int> poly = bridgeHoles(allUv, outerIds, holeIds, "face");
                    std::vector<V2> mergedUv;
                    mergedUv.reserve(poly.size());
                    for (int g : poly) mergedUv.push_back(allUv[g]);
                    const auto mtris = earClip(mergedUv, areaEps, "face", false);
                    for (const auto& t : mtris)
                    {
                        StlTriangle tr{allPts[poly[t[0]]], allPts[poly[t[1]]],
                                       allPts[poly[t[2]]]};
                        const Vector nn = cross(tr.b - tr.a, tr.c - tr.a);
                        if (dot(nn, n) < 0) std::swap(tr.b, tr.c);
                        const scalar a = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                        if (!(a > 0)) cfFatal("STEP: face #" + std::to_string(faceId) + " produced a zero-area triangle");
                        res.tris.push_back(tr);
                        res.area += a;
                        addPoint(tr.a);
                        addPoint(tr.b);
                        addPoint(tr.c);
                    }
                }
                ++res.planarFaces;
            }
            else if (surf.type == "CYLINDRICAL_SURFACE"
                     || surf.type == "CONICAL_SURFACE")
            {
                const bool isCone = surf.type == "CONICAL_SURFACE";
                const Placement pl = placement(f, f.refArg(surf, 1));
                const Val& rv = f.arg(surf, 2);
                if (!rv.isNum()) cfFatal("STEP: " + surf.type + " #" + std::to_string(surfV.ref)
                                         + " radius is not a number");
                const scalar baseRadius = rv.num;
                if (!(baseRadius > 0) || !std::isfinite(baseRadius))
                    cfFatal("STEP: " + surf.type + " #" + std::to_string(surfV.ref)
                            + " radius must be positive and finite");
                scalar semiAngle = 0.0;
                if (isCone)
                {
                    const Val& av = f.arg(surf, 3);
                    if (!av.isNum()) cfFatal("STEP: CONICAL_SURFACE #"
                                             + std::to_string(surfV.ref)
                                             + " semi-angle is not a number");
                    semiAngle = av.num;
                    if (!std::isfinite(semiAngle) || std::abs(semiAngle) >= 1.5)
                        cfFatal("STEP: CONICAL_SURFACE #" + std::to_string(surfV.ref)
                                + " semi-angle must be finite with |angle| < 1.5 rad");
                }
                const scalar tanA = isCone ? std::tan(semiAngle) : 0.0;
                auto radiusAt = [&](scalar s) { return baseRadius + s * tanA; };

                scalar sMin = 0, sMax = 0;
                bool haveS = false;
                int fullCircles = 0;
                int arcCircles = 0;
                scalar refA0 = 0, refSpan = 0;
                bool haveArcRef = false;
                auto onSurface = [&](const Vector& p, const char* what, int id, scalar* sOut)
                {
                    const Vector rel = p - pl.o;
                    const scalar s = dot(rel, pl.z);
                    const Vector rad = rel - pl.z * s;
                    const scalar rr = mag(rad);
                    const scalar want = radiusAt(s);
                    if (!(want > 0) || std::abs(rr - want) > std::max(tolerance, 1e-7 * want))
                        cfFatal(std::string("STEP: ") + what + " #" + std::to_string(id)
                                + " is not on its " + surf.type);
                    if (sOut) *sOut = s;
                };
                for (const Val& ov : oeList.list)
                {
                    if (!ov.isRef()) cfFatal("STEP: EDGE_LOOP holds a non-reference");
                    const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
                    const int ecId = f.refArg(oe, 3);
                    const Val& oeOrient = f.arg(oe, 4);
                    if (oeOrient.kind != Val::Enum)
                        cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                                + " has no orientation flag");
                    const bool forward = oeOrient.isTrue();
                    const Entity& ec = f.get(ecId, "EDGE_CURVE");
                    const int v1 = f.refArg(ec, 1);
                    const int v2 = f.refArg(ec, 2);
                    const int curveId = f.refArg(ec, 3);
                    const Entity& curve = f.entity(curveId);
                    const Val& sameV = f.arg(ec, 4);
                    if (sameV.kind != Val::Enum)
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                + " has no same_sense flag");
                    const bool same = sameV.isTrue();
                    seenEdges.insert(ecId);
                    seenVertices.insert(v1);
                    seenVertices.insert(v2);
                    if (curve.type == "CIRCLE")
                    {
                        const CircleGeometry g = readCircle(f, curveId);
                        const Vector va = vertexPoint(f, v1);
                        const Vector vb = vertexPoint(f, v2);
                        scalar sa = 0, sb = 0;
                        onSurface(va, "circle vertex", curveId, &sa);
                        onSurface(vb, "circle vertex", curveId, &sb);
                        const Vector rc = g.pl.o - pl.o;
                        const scalar sC = dot(rc, pl.z);
                        const Vector offAxis = rc - pl.z * sC;
                        const scalar rAt = radiusAt(sC);
                        if (std::abs(g.radius - rAt) > std::max(tolerance, 1e-7 * rAt))
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " radius does not match its " + surf.type);
                        if (mag(offAxis) > std::max(tolerance, 1e-7 * (rAt + std::abs(sC)))
                            || mag(cross(g.pl.z, pl.z)) > 1e-6)
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " is not coaxial with its " + surf.type);
                        // angular interval in the SURFACE's axis frame (the
                        // circle placement axis may be anti-parallel)
                        const scalar axisSign = dot(g.pl.z, pl.z) >= 0 ? 1.0 : -1.0;
                        const scalar twoPi = 2.0 * 3.14159265358979323846;
                        scalar a0 = 0.0, span = twoPi;
                        if (v1 != v2)
                        {
                            const Vector ras = (forward ? va : vb) - pl.o;
                            const Vector rae = (forward ? vb : va) - pl.o;
                            const scalar th0 = std::atan2(dot(ras, pl.y), dot(ras, pl.x));
                            const scalar th1 = std::atan2(dot(rae, pl.y), dot(rae, pl.x));
                            const scalar dir = axisSign * (same ? 1.0 : -1.0)
                                               * (forward ? 1.0 : -1.0);
                            const scalar raw = dir * (th1 - th0);
                            span = raw - twoPi * std::floor(raw / twoPi);
                            if (span < 1e-12) span += twoPi;
                            a0 = (dir > 0) ? th0 : (th0 - span);
                            a0 -= twoPi * std::floor(a0 / twoPi);
                            ++arcCircles;
                        }
                        else
                        {
                            ++fullCircles;
                        }
                        if (v1 == v2)
                        {
                            a0 = 0.0;
                            span = twoPi;
                        }
                        if (!haveArcRef)
                        {
                            refA0 = a0;
                            refSpan = span;
                            haveArcRef = true;
                        }
                        else
                        {
                            scalar da = std::remainder(a0 - refA0, twoPi);
                            if (std::abs(da) > std::max(1e-6, tolerance / std::max(g.radius, 1e-12))
                                || std::abs(span - refSpan)
                                       > std::max(1e-6, tolerance / std::max(g.radius, 1e-12)))
                                cfFatal("STEP: circular bounds of " + surf.type + " face #"
                                        + std::to_string(faceId)
                                        + " do not span the same angular interval");
                        }
                        if (!haveS) { sMin = sMax = sa; haveS = true; }
                        else { sMin = std::min(sMin, std::min(sa, sb));
                               sMax = std::max(sMax, std::max(sa, sb)); }
                        ++res.circleEdges;
                    }
                    else if (curve.type == "LINE")
                    {
                        const Vector a = vertexPoint(f, v1);
                        const Vector b = vertexPoint(f, v2);
                        scalar sa = 0, sb = 0;
                        onSurface(a, "seam vertex", ecId, &sa);
                        onSurface(b, "seam vertex", ecId, &sb);
                        const Vector dx = b - a;
                        if (!isCone && mag(dx) > 0 && mag(cross(dx, pl.z)) > 1e-6 * mag(dx))
                            cfFatal("STEP: seam LINE #" + std::to_string(curveId)
                                    + " is not parallel to the " + surf.type + " axis");
                        if (isCone && mag(dx) > 0)
                        {
                            // a cone seam is a generator: its midpoint must lie
                            // on the cone too (a chord between two surface
                            // points would cut inside and be caught here)
                            const Vector mid = (a + b) * 0.5;
                            scalar sm = 0;
                            onSurface(mid, "seam midpoint", curveId, &sm);
                        }
                        if (haveS)
                        {
                            sMin = std::min(sMin, std::min(sa, sb));
                            sMax = std::max(sMax, std::max(sa, sb));
                        }
                        else { sMin = std::min(sa, sb); sMax = std::max(sa, sb); haveS = true; }
                    }
                    else
                    {
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId) + " on " + curve.type
                                + " is outside the supported LINE/CIRCLE edge subset");
                    }
                }
                const int totalCircles = fullCircles + arcCircles;
                if (totalCircles < 2 || !haveS || !(sMax - sMin > tolerance)
                    || !haveArcRef || !(refSpan > 1e-12))
                    cfFatal("STEP: " + surf.type + " face #" + std::to_string(faceId)
                            + " needs two circular bounds with distinct axial stations");
                const scalar rMin = radiusAt(sMin), rMax = radiusAt(sMax);
                if (!(rMin > 1e-12) || !(rMax > 1e-12))
                    cfFatal("STEP: " + surf.type + " face #" + std::to_string(faceId)
                            + " radius collapses to non-positive at a bound");
                const int n = arcSegments(std::max(rMin, rMax), tolerance, refSpan);
                const scalar twoPi = 2.0 * 3.14159265358979323846;
                auto surfPoint = [&](int k, scalar s, scalar r)
                {
                    const scalar th = refA0 + refSpan * static_cast<scalar>(k)
                                      / static_cast<scalar>(n);
                    return pl.o + pl.z * s + pl.x * (r * std::cos(th))
                         + pl.y * (r * std::sin(th));
                };
                for (int k = 0; k < n; ++k)
                {
                    // partial arcs share the same angular interval; full
                    // circles wrap k=n back to 0.
                    const scalar thJ = refA0 + refSpan * static_cast<scalar>(k + 1)
                                       / static_cast<scalar>(n);
                    const Vector b0 = surfPoint(k, sMin, rMin);
                    const Vector b1 = pl.o + pl.z * sMin + pl.x * (rMin * std::cos(thJ))
                                      + pl.y * (rMin * std::sin(thJ));
                    const Vector t0 = surfPoint(k, sMax, rMax);
                    const Vector t1 = pl.o + pl.z * sMax + pl.x * (rMax * std::cos(thJ))
                                      + pl.y * (rMax * std::sin(thJ));
                    std::array<StlTriangle, 2> quads = {
                        StlTriangle{b0, b1, t1}, StlTriangle{b0, t1, t0}};
                    for (StlTriangle tr : quads)
                    {
                        const Vector nrm = cross(tr.b - tr.a, tr.c - tr.a);
                        if (!faceSense) std::swap(tr.b, tr.c);
                        const scalar a = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                        if (!(a > 0) || !(mag(nrm) > 0))
                            cfFatal("STEP: " + surf.type + " face #" + std::to_string(faceId)
                                    + " produced a zero-area triangle");
                        res.tris.push_back(tr);
                        res.area += a;
                        addPoint(tr.a);
                        addPoint(tr.b);
                        addPoint(tr.c);
                    }
                }
                (void)twoPi;
                ++res.cylindricalFaces;
            }
            else if (surf.type == "SURFACE_OF_LINEAR_EXTRUSION")
            {
                // 5.740 (SURFSWEEP): swept_curve must be a CIRCLE whose
                // axis aligns with the extrusion vector; the face is the
                // strip between two translated CIRCLE bounds joined by
                // seam LINEs along the extrusion direction.
                // 5.742/5.743 (BSPLINE/NURBS): swept_curve may also be a
                // non-rational B_SPLINE_CURVE_WITH_KNOTS or a rational
                // RATIONAL_B_SPLINE_CURVE lying in a plane perpendicular to
                // the extrusion vector; the face is the strip between two
                // translated B-spline bounds joined by seam LINEs.
                const int sweptId = f.refArg(surf, 1);
                const Entity& swept = f.entity(sweptId);
                if (swept.type == "B_SPLINE_CURVE_WITH_KNOTS"
                    || swept.type == "RATIONAL_B_SPLINE_CURVE")
                {
                    const BSplineCurveData prof = readBSplineCurve(f, sweptId);
                    const int vecId = f.refArg(surf, 2);
                    const Entity& vec = f.get(vecId, "VECTOR");
                    const Val& magV = f.arg(vec, 2);
                    if (!magV.isNum())
                        cfFatal("STEP: VECTOR #" + std::to_string(vecId)
                                + " magnitude is not a number");
                    const scalar magE = magV.num;
                    if (!(magE > 0) || !std::isfinite(magE))
                        cfFatal("STEP: VECTOR #" + std::to_string(vecId)
                                + " magnitude must be positive and finite");
                    const Vector ez = direction(f, f.refArg(vec, 1));
                    scalar pscale = 1.0;
                    for (const Vector& cp : prof.ctrl)
                        pscale = std::max(pscale, 1.0 + mag(cp));
                    const scalar ptol = std::max(tolerance, 1e-7 * pscale);
                    const scalar h0 = dot(prof.ctrl[0], ez);
                    for (const Vector& cp : prof.ctrl)
                        if (std::abs(dot(cp, ez) - h0) > ptol)
                            cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION #"
                                    + std::to_string(surfV.ref)
                                    + " profile is not perpendicular to the extrusion"
                                      " vector");
                    const int profLast = static_cast<int>(prof.ctrl.size()) - 1;
                    const Vector cStart = evalBSplineCurve(prof, prof.knots[prof.degree]);
                    const Vector cEnd = evalBSplineCurve(prof, prof.knots[profLast + 1]);
                    scalar tMin = 0, tMax = 0;
                    bool haveT = false;
                    int splineBounds = 0;
                    for (const Val& ov : oeList.list)
                    {
                        if (!ov.isRef()) cfFatal("STEP: EDGE_LOOP holds a non-reference");
                        const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
                        const int ecId = f.refArg(oe, 3);
                        const Val& oeOrient = f.arg(oe, 4);
                        if (oeOrient.kind != Val::Enum)
                            cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                                    + " has no orientation flag");
                        const Entity& ec = f.get(ecId, "EDGE_CURVE");
                        const int v1 = f.refArg(ec, 1);
                        const int v2 = f.refArg(ec, 2);
                        const int curveId = f.refArg(ec, 3);
                        const Entity& curve = f.entity(curveId);
                        const Val& sameV = f.arg(ec, 4);
                        if (sameV.kind != Val::Enum)
                            cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                    + " has no same_sense flag");
                        const bool same = sameV.isTrue();
                        (void)oeOrient;
                        seenEdges.insert(ecId);
                        seenVertices.insert(v1);
                        seenVertices.insert(v2);
                        if (curve.type == "B_SPLINE_CURVE_WITH_KNOTS"
                            || curve.type == "RATIONAL_B_SPLINE_CURVE")
                        {
                            const BSplineCurveData bc = readBSplineCurve(f, curveId);
                            if (bc.degree != prof.degree
                                || bc.ctrl.size() != prof.ctrl.size()
                                || bc.knots.size() != prof.knots.size()
                                || bc.weights.size() != prof.weights.size())
                                cfFatal("STEP: " + curve.type + " #"
                                        + std::to_string(curveId)
                                        + " does not match the swept profile");
                            for (std::size_t i = 0; i < bc.knots.size(); ++i)
                                if (std::abs(bc.knots[i] - prof.knots[i])
                                    > 1e-12 * (1.0 + std::abs(prof.knots[i])))
                                    cfFatal("STEP: " + curve.type + " #"
                                            + std::to_string(curveId)
                                            + " knots do not match the swept profile");
                            for (std::size_t i = 0; i < bc.weights.size(); ++i)
                                if (std::abs(bc.weights[i] - prof.weights[i])
                                    > 1e-12 * (1.0 + std::abs(prof.weights[i])))
                                    cfFatal("STEP: " + curve.type + " #"
                                            + std::to_string(curveId)
                                            + " weights do not match the swept profile");
                            const Vector delta0 = bc.ctrl[0] - prof.ctrl[0];
                            const scalar t = dot(delta0, ez);
                            if (mag(delta0 - ez * t) > ptol)
                                cfFatal("STEP: " + curve.type + " #"
                                        + std::to_string(curveId)
                                        + " is not a translate of the swept profile");
                            for (std::size_t i = 1; i < bc.ctrl.size(); ++i)
                                if (mag((bc.ctrl[i] - prof.ctrl[i]) - delta0) > ptol)
                                    cfFatal("STEP: " + curve.type + " #"
                                            + std::to_string(curveId)
                                            + " is not a translate of the swept profile");
                            const int bcLast = static_cast<int>(bc.ctrl.size()) - 1;
                            const Vector bStart = evalBSplineCurve(bc, bc.knots[bc.degree]);
                            const Vector bEnd = evalBSplineCurve(bc, bc.knots[bcLast + 1]);
                            const Vector va = vertexPoint(f, v1);
                            const Vector vb = vertexPoint(f, v2);
                            const Vector eStart = same ? va : vb;
                            const Vector eEnd = same ? vb : va;
                            if (mag(eStart - bStart) > ptol || mag(eEnd - bEnd) > ptol)
                                cfFatal("STEP: " + curve.type + " #"
                                        + std::to_string(curveId)
                                        + " vertex is not on its curve endpoint");
                            ++res.splineEdges;
                            if (!haveT)
                            {
                                tMin = tMax = t;
                                haveT = true;
                            }
                            else
                            {
                                tMin = std::min(tMin, t);
                                tMax = std::max(tMax, t);
                            }
                            ++splineBounds;
                        }
                        else if (curve.type == "LINE")
                        {
                            const Vector a = vertexPoint(f, v1);
                            const Vector b = vertexPoint(f, v2);
                            const Vector dx = b - a;
                            if (mag(dx) > 0 && mag(cross(dx, ez)) > 1e-6 * mag(dx))
                                cfFatal("STEP: seam LINE #" + std::to_string(curveId)
                                        + " is not parallel to the extrusion direction");
                            const scalar ta = dot(a, ez) - h0;
                            const scalar tb = dot(b, ez) - h0;
                            for (int side = 0; side < 2; ++side)
                            {
                                const Vector& p = side == 0 ? a : b;
                                const scalar tt = side == 0 ? ta : tb;
                                const Vector q = p - ez * tt;
                                if (std::min(mag(q - cStart), mag(q - cEnd)) > ptol)
                                    cfFatal("STEP: seam LINE #" + std::to_string(curveId)
                                            + " is not on the swept profile endpoints");
                                if (!haveT)
                                {
                                    tMin = tMax = tt;
                                    haveT = true;
                                }
                                else
                                {
                                    tMin = std::min(tMin, tt);
                                    tMax = std::max(tMax, tt);
                                }
                            }
                        }
                        else
                        {
                            cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId) + " on "
                                    + curve.type
                                    + " is outside the supported B-spline/LINE"
                                      " edge subset");
                        }
                    }
                    if (splineBounds < 2 || !haveT || !(tMax - tMin > tolerance))
                        cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION face #"
                                + std::to_string(faceId)
                                + " needs two B-spline bounds at distinct extrusion"
                                  " stations");
                    const std::vector<Vector> profPts = sampleBSpline(prof, tolerance);
                    if (profPts.size() < 2)
                        cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION face #"
                                + std::to_string(faceId)
                                + " profile discretisation produced fewer than 2 points");
                    for (std::size_t k = 0; k + 1 < profPts.size(); ++k)
                    {
                        const Vector b0 = profPts[k] + ez * tMin;
                        const Vector b1 = profPts[k + 1] + ez * tMin;
                        const Vector t0 = profPts[k] + ez * tMax;
                        const Vector t1 = profPts[k + 1] + ez * tMax;
                        std::array<StlTriangle, 2> quads = {
                            StlTriangle{b0, b1, t1}, StlTriangle{b0, t1, t0}};
                        for (StlTriangle tr : quads)
                        {
                            const Vector nrm = cross(tr.b - tr.a, tr.c - tr.a);
                            if (!faceSense) std::swap(tr.b, tr.c);
                            const scalar a = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                            if (!(a > 0) || !(mag(nrm) > 0))
                                cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION face #"
                                        + std::to_string(faceId)
                                        + " produced a zero-area triangle");
                            res.tris.push_back(tr);
                            res.area += a;
                            addPoint(tr.a);
                            addPoint(tr.b);
                            addPoint(tr.c);
                        }
                    }
                    ++res.extrudedFaces;
                }
                else if (swept.type != "CIRCLE")
                    cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION #"
                            + std::to_string(surfV.ref) + " swept_curve is "
                            + swept.type
                            + " (only CIRCLE, B_SPLINE_CURVE_WITH_KNOTS and"
                              " RATIONAL_B_SPLINE_CURVE profiles are supported)");
                else
                {
                const CircleGeometry g = readCircle(f, sweptId);
                const int vecId = f.refArg(surf, 2);
                const Entity& vec = f.get(vecId, "VECTOR");
                const Val& magV = f.arg(vec, 2);
                if (!magV.isNum())
                    cfFatal("STEP: VECTOR #" + std::to_string(vecId)
                            + " magnitude is not a number");
                const scalar magE = magV.num;
                if (!(magE > 0) || !std::isfinite(magE))
                    cfFatal("STEP: VECTOR #" + std::to_string(vecId)
                            + " magnitude must be positive and finite");
                const Vector ez = direction(f, f.refArg(vec, 1));
                if (mag(cross(ez, g.pl.z)) > 1e-6)
                    cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION #"
                            + std::to_string(surfV.ref)
                            + " extrusion vector is not along the swept circle axis");
                const scalar r = g.radius;
                const Vector fx = g.pl.x;
                const Vector fy = cross(ez, fx);
                auto onSurface = [&](const Vector& p, const char* what, int id, scalar* tOut)
                {
                    const Vector rel = p - g.pl.o;
                    const scalar t = dot(rel, ez);
                    const Vector rem = rel - ez * t;
                    if (std::abs(mag(rem) - r) > std::max(tolerance, 1e-7 * r))
                        cfFatal(std::string("STEP: ") + what + " #" + std::to_string(id)
                                + " is not on its SURFACE_OF_LINEAR_EXTRUSION");
                    if (tOut) *tOut = t;
                };
                scalar tMin = 0, tMax = 0;
                bool haveT = false;
                int fullCircles = 0;
                int arcCircles = 0;
                scalar refA0 = 0, refSpan = 0;
                bool haveArcRef = false;
                for (const Val& ov : oeList.list)
                {
                    if (!ov.isRef()) cfFatal("STEP: EDGE_LOOP holds a non-reference");
                    const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
                    const int ecId = f.refArg(oe, 3);
                    const Val& oeOrient = f.arg(oe, 4);
                    if (oeOrient.kind != Val::Enum)
                        cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                                + " has no orientation flag");
                    const bool forward = oeOrient.isTrue();
                    const Entity& ec = f.get(ecId, "EDGE_CURVE");
                    const int v1 = f.refArg(ec, 1);
                    const int v2 = f.refArg(ec, 2);
                    const int curveId = f.refArg(ec, 3);
                    const Entity& curve = f.entity(curveId);
                    const Val& sameV = f.arg(ec, 4);
                    if (sameV.kind != Val::Enum)
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                + " has no same_sense flag");
                    const bool same = sameV.isTrue();
                    seenEdges.insert(ecId);
                    seenVertices.insert(v1);
                    seenVertices.insert(v2);
                    if (curve.type == "CIRCLE")
                    {
                        const CircleGeometry ge = readCircle(f, curveId);
                        if (std::abs(ge.radius - r) > std::max(tolerance, 1e-7 * r))
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " radius does not match its"
                                      " SURFACE_OF_LINEAR_EXTRUSION");
                        const Vector off = ge.pl.o - g.pl.o;
                        if (mag(off - ez * dot(off, ez))
                            > std::max(tolerance, 1e-7 * (r + mag(off))))
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " is not a translate of the swept circle");
                        if (mag(cross(ge.pl.z, ez)) > 1e-6)
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " axis is not along the extrusion direction");
                        const Vector va = vertexPoint(f, v1);
                        const Vector vb = vertexPoint(f, v2);
                        scalar sa = 0, sb = 0;
                        onSurface(va, "circle vertex", curveId, &sa);
                        onSurface(vb, "circle vertex", curveId, &sb);
                        const scalar axisSign = dot(ge.pl.z, ez) >= 0 ? 1.0 : -1.0;
                        const scalar twoPi = 2.0 * 3.14159265358979323846;
                        scalar a0 = 0.0, span = twoPi;
                        if (v1 != v2)
                        {
                            const Vector ras = (forward ? va : vb) - g.pl.o;
                            const Vector rae = (forward ? vb : va) - g.pl.o;
                            const scalar th0 = std::atan2(dot(ras, fy), dot(ras, fx));
                            const scalar th1 = std::atan2(dot(rae, fy), dot(rae, fx));
                            const scalar dir = axisSign * (same ? 1.0 : -1.0)
                                               * (forward ? 1.0 : -1.0);
                            const scalar raw = dir * (th1 - th0);
                            span = raw - twoPi * std::floor(raw / twoPi);
                            if (span < 1e-12) span += twoPi;
                            a0 = (dir > 0) ? th0 : (th0 - span);
                            a0 -= twoPi * std::floor(a0 / twoPi);
                            ++arcCircles;
                        }
                        else
                        {
                            ++fullCircles;
                            a0 = 0.0;
                            span = twoPi;
                        }
                        if (!haveArcRef)
                        {
                            refA0 = a0;
                            refSpan = span;
                            haveArcRef = true;
                        }
                        else
                        {
                            const scalar da = std::remainder(a0 - refA0, twoPi);
                            if (std::abs(da) > std::max(1e-6, tolerance / std::max(r, 1e-12))
                                || std::abs(span - refSpan)
                                       > std::max(1e-6, tolerance / std::max(r, 1e-12)))
                                cfFatal("STEP: circular bounds of"
                                        " SURFACE_OF_LINEAR_EXTRUSION face #"
                                        + std::to_string(faceId)
                                        + " do not span the same angular interval");
                        }
                        if (!haveT) { tMin = tMax = sa; haveT = true; }
                        else
                        {
                            tMin = std::min(tMin, std::min(sa, sb));
                            tMax = std::max(tMax, std::max(sa, sb));
                        }
                        ++res.circleEdges;
                    }
                    else if (curve.type == "LINE")
                    {
                        const Vector a = vertexPoint(f, v1);
                        const Vector b = vertexPoint(f, v2);
                        scalar sa = 0, sb = 0;
                        onSurface(a, "seam vertex", ecId, &sa);
                        onSurface(b, "seam vertex", ecId, &sb);
                        const Vector dx = b - a;
                        if (mag(dx) > 0 && mag(cross(dx, ez)) > 1e-6 * mag(dx))
                            cfFatal("STEP: seam LINE #" + std::to_string(curveId)
                                    + " is not parallel to the extrusion direction");
                        if (haveT)
                        {
                            tMin = std::min(tMin, std::min(sa, sb));
                            tMax = std::max(tMax, std::max(sa, sb));
                        }
                        else
                        {
                            tMin = std::min(sa, sb);
                            tMax = std::max(sa, sb);
                            haveT = true;
                        }
                    }
                    else
                    {
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId) + " on "
                                + curve.type
                                + " is outside the supported LINE/CIRCLE edge subset");
                    }
                }
                const int totalCircles = fullCircles + arcCircles;
                if (totalCircles < 2 || !haveT || !(tMax - tMin > tolerance)
                    || !haveArcRef || !(refSpan > 1e-12))
                    cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION face #"
                            + std::to_string(faceId)
                            + " needs two circular bounds at distinct extrusion stations");
                const int n = arcSegments(r, tolerance, refSpan);
                auto surfPoint = [&](int k, scalar t)
                {
                    const scalar th = refA0 + refSpan * static_cast<scalar>(k)
                                      / static_cast<scalar>(n);
                    return g.pl.o + ez * t + fx * (r * std::cos(th))
                         + fy * (r * std::sin(th));
                };
                for (int k = 0; k < n; ++k)
                {
                    const scalar thJ = refA0 + refSpan * static_cast<scalar>(k + 1)
                                       / static_cast<scalar>(n);
                    const Vector b0 = surfPoint(k, tMin);
                    const Vector b1 = g.pl.o + ez * tMin
                                      + fx * (r * std::cos(thJ))
                                      + fy * (r * std::sin(thJ));
                    const Vector t0 = surfPoint(k, tMax);
                    const Vector t1 = g.pl.o + ez * tMax
                                      + fx * (r * std::cos(thJ))
                                      + fy * (r * std::sin(thJ));
                    std::array<StlTriangle, 2> quads = {
                        StlTriangle{b0, b1, t1}, StlTriangle{b0, t1, t0}};
                    for (StlTriangle tr : quads)
                    {
                        const Vector nrm = cross(tr.b - tr.a, tr.c - tr.a);
                        if (!faceSense) std::swap(tr.b, tr.c);
                        const scalar a = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                        if (!(a > 0) || !(mag(nrm) > 0))
                            cfFatal("STEP: SURFACE_OF_LINEAR_EXTRUSION face #"
                                    + std::to_string(faceId)
                                    + " produced a zero-area triangle");
                        res.tris.push_back(tr);
                        res.area += a;
                        addPoint(tr.a);
                        addPoint(tr.b);
                        addPoint(tr.c);
                    }
                }
                ++res.extrudedFaces;
                }
            }
            else if (surf.type == "SURFACE_OF_REVOLUTION"
                     && (f.entity(f.refArg(surf, 1)).type == "B_SPLINE_CURVE_WITH_KNOTS"
                         || f.entity(f.refArg(surf, 1)).type
                            == "RATIONAL_B_SPLINE_CURVE"))
            {
                // 5.746 (BSREV): swept_curve is a non-rational / rational
                // B-spline meridian generator in an axial half-plane; the
                // face is the revolved strip between two full coaxial circular
                // bounds, joined by two B-spline seam copies of the generator.
                const int sweptId = f.refArg(surf, 1);
                const std::string tag = "SURFACE_OF_REVOLUTION #"
                                      + std::to_string(surfV.ref);
                const BSplineCurveData gen = readBSplineCurve(f, sweptId);
                const Entity& axisEnt = f.get(f.refArg(surf, 2), "AXIS1_PLACEMENT");
                const Vector q = cartesianPoint(f, f.refArg(axisEnt, 1));
                const Vector ez = direction(f, f.refArg(axisEnt, 2));
                const Vector a0 = gen.ctrl.front() - q;
                Vector er = a0 - ez * dot(a0, ez);
                if (!(mag(er) > 1e-12))
                    cfFatal("STEP: " + tag + " generator starts on the revolution axis");
                er = er / mag(er);
                const Vector e2 = cross(ez, er);
                for (const Vector& cp : gen.ctrl)
                {
                    const Vector a = cp - q;
                    if (std::abs(dot(a, e2))
                        > std::max(tolerance, 1e-7 * (1.0 + mag(a))))
                        cfFatal("STEP: " + tag
                                + " generator B-spline is not in an axial plane");
                    if (!(dot(a, er) > 1e-12))
                        cfFatal("STEP: " + tag
                                + " generator B-spline collapses the radius to the axis");
                }
                const std::vector<Vector> stations = sampleBSpline(gen, tolerance);
                if (stations.size() < 2)
                    cfFatal("STEP: " + tag + " generator discretisation is degenerate");
                std::vector<scalar> zs, rs;
                scalar maxR = 0;
                for (const Vector& p : stations)
                {
                    const scalar z = dot(p, ez);
                    const scalar r = dot(p, er);
                    if (!(r > 1e-12))
                        cfFatal("STEP: " + tag
                                + " generator collapses the radius to the axis");
                    if (!zs.empty() && !(z > zs.back()))
                        cfFatal("STEP: " + tag
                                + " generator is not monotone along the revolution axis");
                    zs.push_back(z);
                    rs.push_back(r);
                    maxR = std::max(maxR, r);
                }
                const scalar u0 = gen.knots[gen.degree];
                const scalar u1 = gen.knots[static_cast<int>(gen.ctrl.size())];
                auto genRel = [&](scalar u) -> Vector
                {
                    return evalBSplineCurve(gen, u) - q;
                };
                auto radiusAtZ = [&](scalar z, const char* what) -> scalar
                {
                    if (z < zs.front() - tolerance || z > zs.back() + tolerance)
                        cfFatal(std::string("STEP: ") + what + " is outside its "
                                + tag + " generator");
                    scalar lo = u0, hi = u1;
                    for (int it = 0; it < 64; ++it)
                    {
                        const scalar um = 0.5 * (lo + hi);
                        if (dot(genRel(um), ez) < z) lo = um;
                        else hi = um;
                    }
                    return dot(genRel(0.5 * (lo + hi)), er);
                };
                scalar zMin = 0, zMax = 0;
                bool haveZ = false;
                int circles = 0, seams = 0;
                scalar refA0 = 0, refSpan = 0;
                bool haveArcRef = false;
                for (const Val& ov : oeList.list)
                {
                    if (!ov.isRef()) cfFatal("STEP: EDGE_LOOP holds a non-reference");
                    const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
                    const int ecId = f.refArg(oe, 3);
                    const Val& oeOrient = f.arg(oe, 4);
                    if (oeOrient.kind != Val::Enum)
                        cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                                + " has no orientation flag");
                    const Entity& ec = f.get(ecId, "EDGE_CURVE");
                    const int v1 = f.refArg(ec, 1);
                    const int v2 = f.refArg(ec, 2);
                    const int curveId = f.refArg(ec, 3);
                    const Entity& curve = f.entity(curveId);
                    const Val& sameV = f.arg(ec, 4);
                    if (sameV.kind != Val::Enum)
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                + " has no same_sense flag");
                    seenEdges.insert(ecId);
                    seenVertices.insert(v1);
                    seenVertices.insert(v2);
                    if (curve.type == "CIRCLE")
                    {
                        if (v1 != v2)
                            cfFatal("STEP: " + tag + " with a B-spline generator"
                                    " only supports full circular bounds");
                        const CircleGeometry ge = readCircle(f, curveId);
                        const Vector off = ge.pl.o - q;
                        const scalar zc = dot(off, ez);
                        if (mag(off - ez * zc)
                            > std::max(tolerance, 1e-7 * (ge.radius + mag(off)))
                            || mag(cross(ge.pl.z, ez)) > 1e-6)
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " is not coaxial with " + tag);
                        const scalar rAt = radiusAtZ(zc, "circle");
                        if (!(rAt > 1e-12)
                            || std::abs(ge.radius - rAt)
                               > std::max(tolerance, 1e-7 * rAt))
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " radius does not match " + tag);
                        if (!haveZ)
                        {
                            zMin = zMax = zc;
                            haveZ = true;
                        }
                        else
                        {
                            zMin = std::min(zMin, zc);
                            zMax = std::max(zMax, zc);
                        }
                        refA0 = 0.0;
                        refSpan = 2.0 * 3.14159265358979323846;
                        haveArcRef = true;
                        ++circles;
                        ++res.circleEdges;
                    }
                    else if (curve.type == "B_SPLINE_CURVE_WITH_KNOTS"
                             || curve.type == "RATIONAL_B_SPLINE_CURVE")
                    {
                        const BSplineCurveData sm = readBSplineCurve(f, curveId);
                        const std::vector<Vector> spts = sampleBSpline(sm, tolerance);
                        const std::vector<Vector> rev(spts.rbegin(), spts.rend());
                        auto matches = [&](const std::vector<Vector>& a,
                                           const std::vector<Vector>& b)
                        {
                            if (a.size() != b.size()) return false;
                            for (std::size_t i = 0; i < a.size(); ++i)
                                if (mag(a[i] - b[i])
                                    > std::max(tolerance, 1e-7 * (1.0 + mag(b[i]))))
                                    return false;
                            return true;
                        };
                        if (!matches(spts, stations) && !matches(rev, stations))
                            cfFatal("STEP: seam " + curve.type + " #"
                                    + std::to_string(curveId)
                                    + " does not match the revolution generator");
                        const scalar za = dot(vertexPoint(f, v1) - q, ez);
                        const scalar zb = dot(vertexPoint(f, v2) - q, ez);
                        if (!haveZ)
                        {
                            zMin = std::min(za, zb);
                            zMax = std::max(za, zb);
                            haveZ = true;
                        }
                        else
                        {
                            zMin = std::min(zMin, std::min(za, zb));
                            zMax = std::max(zMax, std::max(za, zb));
                        }
                        ++seams;
                        ++res.splineEdges;
                    }
                    else
                    {
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId) + " on "
                                + curve.type
                                + " is outside the supported B-spline/CIRCLE edge subset");
                    }
                }
                const scalar rMin = radiusAtZ(zMin, "lower circular bound");
                const scalar rMax = radiusAtZ(zMax, "upper circular bound");
                const scalar etol = std::max(tolerance, 1e-7);
                if (circles != 2 || seams != 2 || !haveArcRef
                    || !(zMax - zMin > tolerance)
                    || std::abs(zMin - zs.front()) > etol * (1.0 + std::abs(zMin))
                    || std::abs(zMax - zs.back()) > etol * (1.0 + std::abs(zMax))
                    || std::abs(rMin - rs.front()) > etol * (1.0 + rMin)
                    || std::abs(rMax - rs.back()) > etol * (1.0 + rMax))
                    cfFatal("STEP: " + tag + " with a B-spline generator needs two"
                            " full circular bounds at the generator endpoints and"
                            " two matching seam B-spline edges");
                if (maxR > std::max(rMin, rMax)
                            + std::max(tolerance, 1e-7 * (1.0 + maxR)))
                    cfFatal("STEP: " + tag
                            + " generator radius exceeds the circular bounds");
                const int n = arcSegments(std::max(rMin, rMax), tolerance, refSpan);
                auto surfPoint = [&](std::size_t j, int k)
                {
                    const scalar th = refA0 + refSpan * static_cast<scalar>(k)
                                      / static_cast<scalar>(n);
                    return q + ez * zs[j] + er * (rs[j] * std::cos(th))
                         + e2 * (rs[j] * std::sin(th));
                };
                for (std::size_t j = 0; j + 1 < stations.size(); ++j)
                {
                    for (int k = 0; k < n; ++k)
                    {
                        const scalar thJ = refA0 + refSpan
                                           * static_cast<scalar>(k + 1)
                                           / static_cast<scalar>(n);
                        const Vector b0 = surfPoint(j, k);
                        const Vector b1 = q + ez * zs[j]
                                        + er * (rs[j] * std::cos(thJ))
                                        + e2 * (rs[j] * std::sin(thJ));
                        const Vector t0 = surfPoint(j + 1, k);
                        const Vector t1 = q + ez * zs[j + 1]
                                        + er * (rs[j + 1] * std::cos(thJ))
                                        + e2 * (rs[j + 1] * std::sin(thJ));
                        std::array<StlTriangle, 2> quads = {
                            StlTriangle{b0, b1, t1}, StlTriangle{b0, t1, t0}};
                        for (StlTriangle tr : quads)
                        {
                            const Vector nrm = cross(tr.b - tr.a, tr.c - tr.a);
                            if (!faceSense) std::swap(tr.b, tr.c);
                            const scalar a = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                            if (!(a > 0) || !(mag(nrm) > 0))
                                cfFatal("STEP: " + tag + " face #"
                                        + std::to_string(faceId)
                                        + " produced a zero-area triangle");
                            res.tris.push_back(tr);
                            res.area += a;
                            addPoint(tr.a);
                            addPoint(tr.b);
                            addPoint(tr.c);
                        }
                    }
                }
                ++res.revolvedFaces;
            }
            else if (surf.type == "SURFACE_OF_REVOLUTION")
            {
                // 5.740 (SURFSWEEP): swept_curve must be a LINE generator
                // lying in an axial half-plane; the face is the strip
                // between two coaxial CIRCLE bounds joined by generator
                // seam LINEs.
                const int sweptId = f.refArg(surf, 1);
                const Entity& swept = f.entity(sweptId);
                if (swept.type != "LINE")
                    cfFatal("STEP: SURFACE_OF_REVOLUTION #" + std::to_string(surfV.ref)
                            + " swept_curve is " + swept.type
                            + " (only LINE profiles are supported)");
                const Entity& axisEnt = f.get(f.refArg(surf, 2), "AXIS1_PLACEMENT");
                const Vector q = cartesianPoint(f, f.refArg(axisEnt, 1));
                const Vector ez = direction(f, f.refArg(axisEnt, 2));
                const Entity& line = f.entity(sweptId);
                const Vector p0 = cartesianPoint(f, f.refArg(line, 1));
                const Entity& lineVec = f.get(f.refArg(line, 2), "VECTOR");
                const Vector d = direction(f, f.refArg(lineVec, 1));
                const Vector a0 = p0 - q;
                if (std::abs(dot(ez, cross(a0, d)))
                    > std::max(tolerance, 1e-7 * (mag(a0) + 1.0)))
                    cfFatal("STEP: SURFACE_OF_REVOLUTION #" + std::to_string(surfV.ref)
                            + " generator LINE is not in an axial plane");
                const scalar dAx = dot(d, ez);
                if (std::abs(dAx) < 1e-9)
                    cfFatal("STEP: SURFACE_OF_REVOLUTION #" + std::to_string(surfV.ref)
                            + " generator LINE is perpendicular to the axis"
                              " (planar face; a PLANE surface is expected)");
                const Vector radA = a0 - ez * dot(a0, ez);
                const Vector radD = d - ez * dAx;
                Vector e1;
                {
                    // deterministic cylindrical frame about the axis
                    const Vector helper = std::abs(ez.x) < 0.9 ? Vector{1, 0, 0}
                                                               : Vector{0, 1, 0};
                    e1 = helper - ez * dot(helper, ez);
                    e1 = e1 / mag(e1);
                }
                const Vector e2 = cross(ez, e1);
                const Vector er = mag(radA) > 1e-12 ? radA / mag(radA)
                                                    : radD / std::max(mag(radD), 1e-30);
                auto signedRadiusAt = [&](scalar z) -> scalar
                {
                    const scalar u = (z - dot(a0, ez)) / dAx;
                    const Vector p = a0 + d * u;
                    return dot(p - ez * dot(p, ez), er);
                };
                auto radiusAt = [&](scalar z, const char* what) -> scalar
                {
                    const scalar r = signedRadiusAt(z);
                    if (!(r > 1e-12))
                        cfFatal(std::string("STEP: ") + what
                                + " collapses the SURFACE_OF_REVOLUTION radius to"
                                  " the axis");
                    return r;
                };
                auto onSurface = [&](const Vector& p, const char* what, int id, scalar* zOut)
                {
                    const Vector rel = p - q;
                    const scalar z = dot(rel, ez);
                    const scalar rr = mag(rel - ez * z);
                    const scalar want = signedRadiusAt(z);
                    if (!(want > 1e-12)
                        || std::abs(rr - want) > std::max(tolerance, 1e-7 * want))
                        cfFatal(std::string("STEP: ") + what + " #" + std::to_string(id)
                                + " is not on its SURFACE_OF_REVOLUTION");
                    if (zOut) *zOut = z;
                };
                scalar zMin = 0, zMax = 0;
                bool haveZ = false;
                int fullCircles = 0;
                int arcCircles = 0;
                scalar refA0 = 0, refSpan = 0;
                bool haveArcRef = false;
                for (const Val& ov : oeList.list)
                {
                    if (!ov.isRef()) cfFatal("STEP: EDGE_LOOP holds a non-reference");
                    const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
                    const int ecId = f.refArg(oe, 3);
                    const Val& oeOrient = f.arg(oe, 4);
                    if (oeOrient.kind != Val::Enum)
                        cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                                + " has no orientation flag");
                    const bool forward = oeOrient.isTrue();
                    const Entity& ec = f.get(ecId, "EDGE_CURVE");
                    const int v1 = f.refArg(ec, 1);
                    const int v2 = f.refArg(ec, 2);
                    const int curveId = f.refArg(ec, 3);
                    const Entity& curve = f.entity(curveId);
                    const Val& sameV = f.arg(ec, 4);
                    if (sameV.kind != Val::Enum)
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                + " has no same_sense flag");
                    const bool same = sameV.isTrue();
                    seenEdges.insert(ecId);
                    seenVertices.insert(v1);
                    seenVertices.insert(v2);
                    if (curve.type == "CIRCLE")
                    {
                        const CircleGeometry ge = readCircle(f, curveId);
                        const Vector off = ge.pl.o - q;
                        const scalar zc = dot(off, ez);
                        if (mag(off - ez * zc)
                            > std::max(tolerance, 1e-7 * (ge.radius + mag(off))))
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " is not centred on the SURFACE_OF_REVOLUTION"
                                      " axis");
                        if (mag(cross(ge.pl.z, ez)) > 1e-6)
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " axis is not along the revolution axis");
                        const scalar rAt = signedRadiusAt(zc);
                        if (!(rAt > 1e-12)
                            || std::abs(ge.radius - rAt) > std::max(tolerance, 1e-7 * rAt))
                            cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                    + " radius does not match its"
                                      " SURFACE_OF_REVOLUTION");
                        const Vector va = vertexPoint(f, v1);
                        const Vector vb = vertexPoint(f, v2);
                        scalar sa = 0, sb = 0;
                        onSurface(va, "circle vertex", curveId, &sa);
                        onSurface(vb, "circle vertex", curveId, &sb);
                        const scalar axisSign = dot(ge.pl.z, ez) >= 0 ? 1.0 : -1.0;
                        const scalar twoPi = 2.0 * 3.14159265358979323846;
                        scalar a0 = 0.0, span = twoPi;
                        if (v1 != v2)
                        {
                            const Vector ras = (forward ? va : vb) - q;
                            const Vector rae = (forward ? vb : va) - q;
                            const scalar th0 = std::atan2(dot(ras, e2), dot(ras, e1));
                            const scalar th1 = std::atan2(dot(rae, e2), dot(rae, e1));
                            const scalar dir = axisSign * (same ? 1.0 : -1.0)
                                               * (forward ? 1.0 : -1.0);
                            const scalar raw = dir * (th1 - th0);
                            span = raw - twoPi * std::floor(raw / twoPi);
                            if (span < 1e-12) span += twoPi;
                            a0 = (dir > 0) ? th0 : (th0 - span);
                            a0 -= twoPi * std::floor(a0 / twoPi);
                            ++arcCircles;
                        }
                        else
                        {
                            ++fullCircles;
                            a0 = 0.0;
                            span = twoPi;
                        }
                        if (!haveArcRef)
                        {
                            refA0 = a0;
                            refSpan = span;
                            haveArcRef = true;
                        }
                        else
                        {
                            const scalar da = std::remainder(a0 - refA0, twoPi);
                            if (std::abs(da) > std::max(1e-6, tolerance / std::max(rAt, 1e-12))
                                || std::abs(span - refSpan)
                                       > std::max(1e-6, tolerance / std::max(rAt, 1e-12)))
                                cfFatal("STEP: circular bounds of SURFACE_OF_REVOLUTION"
                                        " face #" + std::to_string(faceId)
                                        + " do not span the same angular interval");
                        }
                        if (!haveZ) { zMin = zMax = zc; haveZ = true; }
                        else
                        {
                            zMin = std::min(zMin, std::min(sa, sb));
                            zMax = std::max(zMax, std::max(sa, sb));
                        }
                        ++res.circleEdges;
                    }
                    else if (curve.type == "LINE")
                    {
                        const Vector a = vertexPoint(f, v1);
                        const Vector b = vertexPoint(f, v2);
                        scalar sa = 0, sb = 0;
                        onSurface(a, "seam vertex", ecId, &sa);
                        onSurface(b, "seam vertex", ecId, &sb);
                        const Vector dx = b - a;
                        if (mag(dx) > 0 && mag(cross(dx, d)) > 1e-6 * mag(dx))
                            cfFatal("STEP: seam LINE #" + std::to_string(curveId)
                                    + " is not parallel to the revolution generator");
                        if (mag(dx) > 0)
                        {
                            // a seam on a revolved surface is a generator:
                            // its midpoint must lie on the surface too
                            const Vector mid = (a + b) * 0.5;
                            scalar sm = 0;
                            onSurface(mid, "seam midpoint", curveId, &sm);
                        }
                        if (haveZ)
                        {
                            zMin = std::min(zMin, std::min(sa, sb));
                            zMax = std::max(zMax, std::max(sa, sb));
                        }
                        else
                        {
                            zMin = std::min(sa, sb);
                            zMax = std::max(sa, sb);
                            haveZ = true;
                        }
                    }
                    else
                    {
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId) + " on "
                                + curve.type
                                + " is outside the supported LINE/CIRCLE edge subset");
                    }
                }
                const int totalCircles = fullCircles + arcCircles;
                if (totalCircles < 2 || !haveZ || !(zMax - zMin > tolerance)
                    || !haveArcRef || !(refSpan > 1e-12))
                    cfFatal("STEP: SURFACE_OF_REVOLUTION face #" + std::to_string(faceId)
                            + " needs two circular bounds with distinct axial stations");
                const scalar rMin = radiusAt(zMin, "lower circular bound");
                const scalar rMax = radiusAt(zMax, "upper circular bound");
                const int n = arcSegments(std::max(rMin, rMax), tolerance, refSpan);
                auto surfPoint = [&](int k, scalar z, scalar r)
                {
                    const scalar th = refA0 + refSpan * static_cast<scalar>(k)
                                      / static_cast<scalar>(n);
                    return q + ez * z + e1 * (r * std::cos(th))
                         + e2 * (r * std::sin(th));
                };
                for (int k = 0; k < n; ++k)
                {
                    const scalar thJ = refA0 + refSpan * static_cast<scalar>(k + 1)
                                       / static_cast<scalar>(n);
                    const Vector b0 = surfPoint(k, zMin, rMin);
                    const Vector b1 = q + ez * zMin + e1 * (rMin * std::cos(thJ))
                                      + e2 * (rMin * std::sin(thJ));
                    const Vector t0 = surfPoint(k, zMax, rMax);
                    const Vector t1 = q + ez * zMax + e1 * (rMax * std::cos(thJ))
                                      + e2 * (rMax * std::sin(thJ));
                    std::array<StlTriangle, 2> quads = {
                        StlTriangle{b0, b1, t1}, StlTriangle{b0, t1, t0}};
                    for (StlTriangle tr : quads)
                    {
                        const Vector nrm = cross(tr.b - tr.a, tr.c - tr.a);
                        if (!faceSense) std::swap(tr.b, tr.c);
                        const scalar a = 0.5 * mag(cross(tr.b - tr.a, tr.c - tr.a));
                        if (!(a > 0) || !(mag(nrm) > 0))
                            cfFatal("STEP: SURFACE_OF_REVOLUTION face #"
                                    + std::to_string(faceId)
                                    + " produced a zero-area triangle");
                        res.tris.push_back(tr);
                        res.area += a;
                        addPoint(tr.a);
                        addPoint(tr.b);
                        addPoint(tr.c);
                    }
                }
                ++res.revolvedFaces;
            }
            else if (surf.type == "SPHERICAL_SURFACE")
            {
                if (bounds.list.size() < 1 || bounds.list.size() > 2)
                    cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                            + " supports one or two circular bounds");
                const Placement pl = placement(f, f.refArg(surf, 1));
                const Val& rv = f.arg(surf, 2);
                if (!rv.isNum()) cfFatal("STEP: SPHERICAL_SURFACE #"
                                         + std::to_string(surfV.ref)
                                         + " radius is not a number");
                const scalar R = rv.num;
                if (!(R > 0) || !std::isfinite(R))
                    cfFatal("STEP: SPHERICAL_SURFACE #" + std::to_string(surfV.ref)
                            + " radius must be positive and finite");
                struct SphereCircle
                {
                    CircleGeometry g;
                    scalar s0 = 0;
                    scalar rc = 0;
                    scalar dirSign = 1;
                };
                auto parseCircle = [&](const Val& oeLoop, int ecOut) -> SphereCircle
                {
                    if (!oeLoop.isList() || oeLoop.list.size() != 1)
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " bound must have exactly one circular edge");
                    const Val& ov = oeLoop.list[0];
                    if (!ov.isRef()) cfFatal("STEP: EDGE_LOOP holds a non-reference");
                    const Entity& oe = f.get(ov.ref, "ORIENTED_EDGE");
                    const int ecId = f.refArg(oe, 3);
                    const Val& oeOrient = f.arg(oe, 4);
                    if (oeOrient.kind != Val::Enum)
                        cfFatal("STEP: ORIENTED_EDGE #" + std::to_string(ov.ref)
                                + " has no orientation flag");
                    const bool forward = oeOrient.isTrue();
                    const Entity& ec = f.get(ecId, "EDGE_CURVE");
                    if (f.refArg(ec, 1) != f.refArg(ec, 2))
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " boundary must be a full circle");
                    const int curveId = f.refArg(ec, 3);
                    const Entity& curve = f.entity(curveId);
                    if (curve.type != "CIRCLE")
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " boundary edge must be CIRCLE");
                    const Val& sameV = f.arg(ec, 4);
                    if (sameV.kind != Val::Enum)
                        cfFatal("STEP: EDGE_CURVE #" + std::to_string(ecId)
                                + " has no same_sense flag");
                    const bool same = sameV.isTrue();
                    SphereCircle info;
                    info.g = readCircle(f, curveId);
                    const int vtx = f.refArg(ec, 1);
                    seenEdges.insert(ecId);
                    seenVertices.insert(vtx);
                    const Vector va = vertexPoint(f, vtx);
                    const Vector relc = info.g.pl.o - pl.o;
                    info.s0 = dot(relc, pl.z);
                    const Vector offAxis = relc - pl.z * info.s0;
                    if (mag(offAxis) > std::max(tolerance, 1e-7 * (R + std::abs(info.s0)))
                        || mag(cross(info.g.pl.z, pl.z)) > 1e-6)
                        cfFatal("STEP: CIRCLE #" + std::to_string(curveId)
                                + " is not coaxial with its SPHERICAL_SURFACE");
                    if (std::abs(dot(va - info.g.pl.o, info.g.pl.z)) > tolerance
                        || std::abs(mag(va - info.g.pl.o) - info.g.radius)
                               > std::max(tolerance, 1e-7 * R)
                        || std::abs(mag(va - pl.o) - R) > std::max(tolerance, 1e-7 * R))
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " boundary circle does not lie on the sphere");
                    info.rc = std::sqrt(std::max(0.0, R * R - info.s0 * info.s0));
                    if (std::abs(info.g.radius - info.rc)
                        > std::max(tolerance, 1e-7 * R))
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " boundary circle radius does not match its axial station");
                    const scalar axisSign = dot(info.g.pl.z, pl.z) >= 0 ? 1.0 : -1.0;
                    info.dirSign = axisSign * (same ? 1.0 : -1.0) * (forward ? 1.0 : -1.0);
                    (void)ecOut;
                    return info;
                };
                SphereCircle c0 = parseCircle(oeList, faceId);
                auto emitS = [&](Vector a, Vector b, Vector c)
                {
                    const Vector cen = (a + b + c) / 3.0;
                    Vector nrm = cross(b - a, c - a);
                    if (!(mag(nrm) > 0))
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " produced a zero-area triangle");
                    if (dot(nrm, cen - pl.o) < 0) std::swap(b, c);
                    if (!faceSense) std::swap(b, c);
                    const scalar aa = 0.5 * mag(cross(b - a, c - a));
                    if (!(aa > 0))
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " produced a zero-area triangle");
                    res.tris.push_back(StlTriangle{a, b, c});
                    res.area += aa;
                    addPoint(a); addPoint(b); addPoint(c);
                };
                const scalar twoPi = 2.0 * 3.14159265358979323846;
                const scalar thetaMax = (tolerance / R < 2.0)
                    ? 2.0 * std::acos(std::max(-1.0, 1.0 - tolerance / R)) : 2.0;
                const scalar dth = thetaMax > 0 ? thetaMax : 0.1;
                if (bounds.list.size() == 1)
                {
                    const bool north = c0.dirSign > 0;
                    const scalar theta0 = std::acos(std::max(-1.0, std::min(1.0, c0.s0 / R)));
                    const scalar thetaEnd = north ? 0.0 : 3.14159265358979323846;
                    const int m = std::max(1, static_cast<int>(std::ceil(
                        std::abs(thetaEnd - theta0) / dth)));
                    const int nLon = std::max(3, std::min(4096,
                        arcSegments(c0.rc > 1e-12 ? c0.rc : R, tolerance, twoPi)));
                    std::vector<std::vector<Vector>> rings(m);
                    for (int k = 0; k < m; ++k)
                    {
                        const scalar th = theta0 + (thetaEnd - theta0)
                                          * static_cast<scalar>(k) / static_cast<scalar>(m);
                        rings[k].reserve(nLon);
                        for (int j = 0; j < nLon; ++j)
                        {
                            const scalar ph = twoPi * static_cast<scalar>(j)
                                              / static_cast<scalar>(nLon);
                            const Vector er = c0.g.pl.x * std::cos(ph)
                                            + c0.g.pl.y * std::sin(ph);
                            rings[k].push_back(pl.o + pl.z * (R * std::cos(th))
                                               + er * (R * std::sin(th)));
                        }
                    }
                    for (int k = 0; k + 1 < m; ++k)
                    {
                        for (int j = 0; j < nLon; ++j)
                        {
                            const int jn = (j + 1) % nLon;
                            emitS(rings[k][j], rings[k + 1][j], rings[k + 1][jn]);
                            emitS(rings[k][j], rings[k + 1][jn], rings[k][jn]);
                        }
                    }
                    const Vector pole = north ? (pl.o + pl.z * R) : (pl.o - pl.z * R);
                    for (int j = 0; j < nLon; ++j)
                        emitS(rings[m - 1][j], pole, rings[m - 1][(j + 1) % nLon]);
                }
                else
                {
                    const Val& b2 = bounds.list[1];
                    if (!b2.isRef()) cfFatal("STEP: ADVANCED_FACE bound is not a reference");
                    const Entity& bnd2 = f.entity(b2.ref);
                    if (bnd2.type != "FACE_INNER_BOUND" && bnd2.type != "FACE_OUTER_BOUND"
                        && bnd2.type != "FACE_BOUND")
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " second bound is not a face bound");
                    const Entity& lp2 = f.get(f.refArg(bnd2, 1), "EDGE_LOOP");
                    const Val& oes2 = f.arg(lp2, 1);
                    const SphereCircle c1 = parseCircle(oes2, faceId);
                    if (std::abs(c1.s0 - c0.s0) <= tolerance)
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " two circular bounds are at the same axial station");
                    if (dot(c0.g.pl.x, c1.g.pl.x) < 1.0 - 1e-9
                        || dot(c0.g.pl.y, c1.g.pl.y) < 1.0 - 1e-9)
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " two circular bounds have different angular frames");
                    const scalar thA = std::acos(std::max(-1.0, std::min(1.0, c0.s0 / R)));
                    const scalar thB = std::acos(std::max(-1.0, std::min(1.0, c1.s0 / R)));
                    const scalar theta0 = std::min(thA, thB);
                    const scalar theta1 = std::max(thA, thB);
                    const int n0 = std::max(3, std::min(4096,
                        arcSegments(c0.rc > 1e-12 ? c0.rc : R, tolerance, twoPi)));
                    const int n1 = std::max(3, std::min(4096,
                        arcSegments(c1.rc > 1e-12 ? c1.rc : R, tolerance, twoPi)));
                    if (n0 != n1)
                        cfFatal("STEP: SPHERICAL_SURFACE face #" + std::to_string(faceId)
                                + " spherical zone needs equal boundary discretisation ("
                                + std::to_string(n0) + " vs " + std::to_string(n1)
                                + ")");
                    const int nLon = n0;
                    const int m = std::max(1, static_cast<int>(std::ceil(
                        (theta1 - theta0) / dth)));
                    std::vector<std::vector<Vector>> rings(m + 1);
                    for (int k = 0; k <= m; ++k)
                    {
                        const scalar th = theta0 + (theta1 - theta0)
                                          * static_cast<scalar>(k) / static_cast<scalar>(m);
                        rings[k].reserve(nLon);
                        for (int j = 0; j < nLon; ++j)
                        {
                            const scalar ph = twoPi * static_cast<scalar>(j)
                                              / static_cast<scalar>(nLon);
                            const Vector er = c0.g.pl.x * std::cos(ph)
                                            + c0.g.pl.y * std::sin(ph);
                            rings[k].push_back(pl.o + pl.z * (R * std::cos(th))
                                               + er * (R * std::sin(th)));
                        }
                    }
                    for (int k = 0; k < m; ++k)
                    {
                        for (int j = 0; j < nLon; ++j)
                        {
                            const int jn = (j + 1) % nLon;
                            emitS(rings[k][j], rings[k + 1][j], rings[k + 1][jn]);
                            emitS(rings[k][j], rings[k + 1][jn], rings[k][jn]);
                        }
                    }
                }
                ++res.circleEdges;
                ++res.sphericalFaces;
            }
            else
            {
                cfFatal("STEP: ADVANCED_FACE #" + std::to_string(faceId) + " uses surface "
                        + surf.type + " which is outside the supported analytic/swept"
                        " surface subset (not supported)");
            }
            ++res.faces;
        }
    }
    res.edges = static_cast<int>(seenEdges.size());
    res.vertices = static_cast<int>(seenVertices.size());
    res.triangles = static_cast<int>(res.tris.size());
    // signed volume by the divergence theorem
    scalar vol = 0;
    for (const auto& t : res.tris)
        vol += dot(t.a, cross(t.b, t.c)) / 6.0;
    res.volume = vol;
    if (!(std::abs(res.volume) > 0))
        cfFatal("STEP: solid has zero volume");
    if (res.volume < 0)
        cfFatal("STEP: solid came out with inward normals (negative volume)");
    return res;
}

} // namespace cf