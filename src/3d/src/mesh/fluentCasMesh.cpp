// Fluent legacy ASCII case-file grid reader (5.735 CASREAD, skeleton).
//
// A character-stream scanner tokenizes the scheme-like section structure,
// a dispatcher consumes the grid sections (2/10/12/13/18/39/45) and
// records the rest as skipped, and a validator closes the book: the
// declaration counts, the per-zone index coverage, the face-body widths,
// the connectivity ranges and the zone type whitelists. Everything that
// does not parse or does not add up is a loud cfFatal; the format's own
// forward-compatibility contract (new section types may appear) is the
// one documented skip path. See FluentCasMesh.h for the grammar.
#include "cf/fvm/FluentCasMesh.h"

#include "cf/common/Error.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>

namespace cf
{
namespace
{

struct Section
{
    int id = 0;
    std::string inner; // section text between the outer parentheses
};

// whole-file scan: top-level "(<decimal id> <inner>)" sections; quote
// aware (a section string may contain parentheses and \" escapes).
std::vector<Section> scanSections(const std::string& src, const std::string& path)
{
    std::vector<Section> out;
    std::size_t i = 0;
    const std::size_t n = src.size();
    while (i < n)
    {
        const char c = src[i];
        if (std::isspace(static_cast<unsigned char>(c)))
        {
            ++i;
            continue;
        }
        if (c != '(')
            cfFatal("fluentCas: '" + path + "' has unexpected top-level"
                    " character '" + std::string(1, c) + "'");
        ++i;
        // decimal section id
        while (i < n && std::isspace(static_cast<unsigned char>(src[i]))) ++i;
        if (i >= n || !std::isdigit(static_cast<unsigned char>(src[i])))
            cfFatal("fluentCas: '" + path + "' has a section without a"
                    " decimal id");
        long id = 0;
        while (i < n && std::isdigit(static_cast<unsigned char>(src[i])))
        {
            id = id * 10 + (src[i] - '0');
            if (id > 1000000)
                cfFatal("fluentCas: '" + path + "' has an absurd section id");
            ++i;
        }
        // quote-aware depth scan to the matching close
        int depth = 1;
        bool inQuote = false;
        std::string inner;
        bool closed = false;
        while (i < n)
        {
            const char ch = src[i++];
            if (inQuote)
            {
                if (ch == '\\' && i < n)
                {
                    inner += ch;
                    inner += src[i++];
                    continue;
                }
                if (ch == '"') inQuote = false;
                inner += ch;
                continue;
            }
            if (ch == '"') inQuote = true;
            else if (ch == '(') ++depth;
            else if (ch == ')')
            {
                if (--depth == 0)
                {
                    closed = true;
                    break;
                }
            }
            inner += ch;
        }
        if (!closed)
            cfFatal("fluentCas: '" + path + "' ends inside section " +
                    std::to_string(id) + " (unbalanced parentheses)");
        if (inQuote)
            cfFatal("fluentCas: '" + path + "' ends inside a quoted string"
                    " in section " + std::to_string(id));
        if (id >= 2000 && id <= 3999)
            cfFatal("fluentCas: '" + path + "' carries binary section " +
                    std::to_string(id) + " - the reader is ASCII only;"
                    " export the case as formatted ASCII");
        out.push_back({static_cast<int>(id), inner});
    }
    return out;
}

// split a section body into its top-level parenthesized blocks
// (quote aware); the text outside blocks must be whitespace.
std::vector<std::string> splitBlocks(const std::string& inner,
                                     int id, const std::string& path)
{
    std::vector<std::string> out;
    std::size_t i = 0;
    const std::size_t n = inner.size();
    while (i < n)
    {
        if (std::isspace(static_cast<unsigned char>(inner[i])))
        {
            ++i;
            continue;
        }
        if (inner[i] != '(')
            cfFatal("fluentCas: '" + path + "' section " +
                    std::to_string(id) + " has text outside its"
                    " parenthesized blocks");
        int depth = 0;
        bool inQuote = false;
        std::string block;
        while (i < n)
        {
            const char ch = inner[i++];
            block += ch;
            if (inQuote)
            {
                if (ch == '\\' && i < n)
                {
                    block += inner[i++];
                    continue;
                }
                if (ch == '"') inQuote = false;
                continue;
            }
            if (ch == '"') inQuote = true;
            else if (ch == '(') ++depth;
            else if (ch == ')')
            {
                if (--depth == 0) break;
            }
        }
        if (depth != 0 || inQuote)
            cfFatal("fluentCas: '" + path + "' section " +
                    std::to_string(id) + " ends inside a block");
        out.push_back(block);
    }
    return out;
}

// tokenize one block: whitespace-separated tokens, quoted strings kept
// whole (quotes included); the enclosing parentheses of a split block
// are stripped first.
std::vector<std::string> tokenize(const std::string& block, int id,
                                  const std::string& path)
{
    std::size_t i = 0;
    std::size_t n = block.size();
    std::vector<std::string> out;
    if (n >= 2 && block.front() == '(' && block.back() == ')')
    {
        i = 1;
        --n;
    }
    while (i < n)
    {
        if (std::isspace(static_cast<unsigned char>(block[i])))
        {
            ++i;
            continue;
        }
        std::string tok;
        if (block[i] == '(' || block[i] == ')')
            cfFatal("fluentCas: '" + path + "' section " +
                    std::to_string(id) + " has nested parentheses where"
                    " flat tokens are required");
        if (block[i] == '"')
        {
            tok += block[i++];
            bool closed = false;
            while (i < n)
            {
                const char ch = block[i++];
                tok += ch;
                if (ch == '\\' && i < n)
                {
                    tok += block[i++];
                    continue;
                }
                if (ch == '"')
                {
                    closed = true;
                    break;
                }
            }
            if (!closed)
                cfFatal("fluentCas: '" + path + "' section " +
                        std::to_string(id) + " ends inside a quoted token");
            out.push_back(tok);
            continue;
        }
        while (i < n && !std::isspace(static_cast<unsigned char>(block[i])))
            tok += block[i++];
        out.push_back(tok);
    }
    return out;
}

std::string stripQuotes(const std::string& tok)
{
    std::size_t a = 0, b = tok.size();
    while (a < b && std::isspace(static_cast<unsigned char>(tok[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(tok[b - 1]))) --b;
    if (b - a >= 2 && tok[a] == '"' && tok[b - 1] == '"')
    {
        const std::string s = tok.substr(a + 1, b - a - 2);
        std::string out;
        for (std::size_t i = 0; i < s.size(); ++i)
        {
            // the format escapes a literal quote as \" inside a quoted
            // string; unescape it for reporting
            if (s[i] == '\\' && i + 1 < s.size() && s[i + 1] == '"')
            {
                out += '"';
                ++i;
                continue;
            }
            out += s[i];
        }
        return out;
    }
    return tok.substr(a, b - a);
}

unsigned long parseHex(const std::string& tok, const char* what,
                       int id, const std::string& path)
{
    if (tok.empty())
        cfFatal(std::string("fluentCas: missing ") + what + " in section " +
                std::to_string(id) + " of '" + path + "'");
    for (const char c : tok)
        if (!std::isxdigit(static_cast<unsigned char>(c)))
            cfFatal(std::string("fluentCas: '") + tok + "' is not a hex " +
                    what + " in section " + std::to_string(id) + " of '" +
                    path + "'");
    return std::strtoul(tok.c_str(), nullptr, 16);
}

unsigned long parseDec(const std::string& tok, const char* what,
                       int id, const std::string& path)
{
    if (tok.empty())
        cfFatal(std::string("fluentCas: missing ") + what + " in section " +
                std::to_string(id) + " of '" + path + "'");
    for (const char c : tok)
        if (!std::isdigit(static_cast<unsigned char>(c)))
            cfFatal(std::string("fluentCas: '") + tok + "' is not a decimal " +
                    what + " in section " + std::to_string(id) + " of '" +
                    path + "'");
    return std::strtoul(tok.c_str(), nullptr, 10);
}

double parseDouble(const std::string& tok, const char* what, int id,
                   const std::string& path)
{
    const char* s = tok.c_str();
    char* end = nullptr;
    const double v = std::strtod(s, &end);
    if (end == s || *end != '\0' || !std::isfinite(v))
        cfFatal(std::string("fluentCas: '") + tok + "' is not a finite " +
                what + " in section " + std::to_string(id) + " of '" +
                path + "'");
    return v;
}

const char* cellZoneType(unsigned long t)
{
    switch (t)
    {
        case 1: return "fluid";
        case 17: return "solid";
        default: return nullptr;
    }
}

const char* elementType(unsigned long t)
{
    switch (t)
    {
        case 0: return "mixed";
        case 1: return "triangle";
        case 2: return "quadrilateral";
        case 3: return "tetrahedron";
        case 4: return "hexahedron";
        case 5: return "wedge";
        case 6: return "pyramid";
        default: return nullptr;
    }
}

const char* faceBcType(unsigned long t)
{
    switch (t)
    {
        case 2: return "interior";
        case 3: return "wall";
        case 4: return "pressure-inlet";
        case 5: return "pressure-outlet";
        case 7: return "symmetry";
        case 8: return "periodic-shadow";
        case 9: return "pressure-far-field";
        case 10: return "velocity-inlet";
        case 12: return "periodic";
        case 14: return "porous-jump";
        case 20: return "mass-flow-inlet";
        case 24: return "interface";
        case 31: return "parent";
        case 36: return "outflow";
        case 37: return "axis";
        default: return nullptr;
    }
}

const char* faceType(unsigned long t)
{
    switch (t)
    {
        case 0: return "mixed";
        case 3: return "triangle";
        case 4: return "quadrilateral";
        default: return nullptr;
    }
}

} // namespace

const char* FluentCasMesh::cellZoneTypeName(unsigned long t)
{
    return cellZoneType(t);
}

const char* FluentCasMesh::elementTypeName(unsigned long t)
{
    return elementType(t);
}

const char* FluentCasMesh::faceBcTypeName(unsigned long t)
{
    return faceBcType(t);
}

const char* FluentCasMesh::faceTypeName(unsigned long t)
{
    return faceType(t);
}

namespace
{

// one zone's [first, last] interval, for the coverage bookkeeping
struct Interval
{
    unsigned long first = 0;
    unsigned long last = 0;
    unsigned long id = 0;
};

void sortAndCheckIntervals(std::vector<Interval>& iv, unsigned long total,
                           const char* what, const std::string& path)
{
    if (iv.empty())
        cfFatal(std::string("fluentCas: '") + path + "' declares " +
                std::to_string(total) + " " + what + " but carries no " +
                what + " zone");
    for (std::size_t a = 0; a < iv.size(); ++a)
        for (std::size_t b = a + 1; b < iv.size(); ++b)
            if (!(iv[b].last < iv[a].first || iv[a].last < iv[b].first))
                cfFatal(std::string("fluentCas: '") + path + "' " + what +
                        " zones " + std::to_string(iv[a].id) + " and " +
                        std::to_string(iv[b].id) + " overlap");
    for (std::size_t a = 0; a < iv.size(); ++a)
        if (iv[a].first > iv[a].last || iv[a].last == 0 ||
            iv[a].last > total)
            cfFatal(std::string("fluentCas: '") + path + "' " + what +
                    " zone " + std::to_string(iv[a].id) + " spans [" +
                    std::to_string(iv[a].first) + "," +
                    std::to_string(iv[a].last) + "] which is empty or" +
                    " outside the declared count " +
                    std::to_string(total));
    // ascending coverage 1..total with no gaps
    unsigned long expect = 1;
    for (const Interval& z : iv)
    {
        if (z.first != expect)
            cfFatal(std::string("fluentCas: '") + path + "' " + what +
                    " zones leave a gap at index " +
                    std::to_string(expect));
        expect = z.last + 1;
    }
    if (expect != total + 1)
        cfFatal(std::string("fluentCas: '") + path + "' " + what +
                " zones end at " + std::to_string(expect - 1) +
                " but the grid declares " + std::to_string(total));
}

} // namespace

FluentCasData FluentCasMesh::parse(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in)
        cfFatal("fluentCas: cannot open '" + path + "'");
    std::ostringstream ss;
    ss << in.rdbuf();
    const std::string src = ss.str();
    if (src.find('\0') != std::string::npos)
        cfFatal("fluentCas: '" + path + "' contains binary bytes - the"
                " reader is ASCII only");

    FluentCasData d;
    std::vector<Interval> nodeIv, cellIv, faceIv;
    std::map<std::pair<unsigned long, bool>, std::string> zoneNames;
    std::vector<int> skip;

    const std::vector<Section> sections = scanSections(src, path);
    if (sections.empty())
        cfFatal("fluentCas: '" + path + "' carries no sections");
    for (const Section& s : sections)
    {
        switch (s.id)
        {
            case 0: // comment
                break;
            case 1: // header: keep the first one
                if (d.header.empty())
                    d.header = stripQuotes(s.inner);
                break;
            case 2: // dimension
            {
                const std::vector<std::string> tk =
                    tokenize(s.inner, s.id, path);
                if (tk.size() != 1)
                    cfFatal("fluentCas: '" + path + "' section (2) must be"
                            " exactly (2 ND)");
                d.dimension = static_cast<int>(parseDec(tk[0], "dimension",
                                                        s.id, path));
                break;
            }
            case 10: // nodes
            {
                const std::vector<std::string> blocks =
                    splitBlocks(s.inner, s.id, path);
                if (blocks.empty())
                    cfFatal("fluentCas: '" + path + "' section (10) has no"
                            " head");
                const std::vector<std::string> tk =
                    tokenize(blocks[0], s.id, path);
                if (tk.size() != 4 && tk.size() != 5)
                    cfFatal("fluentCas: '" + path + "' node head must be"
                            " (zone first last type [ND])");
                const unsigned long zone =
                    parseHex(tk[0], "zone-id", s.id, path);
                const unsigned long first =
                    parseHex(tk[1], "first-index", s.id, path);
                const unsigned long last =
                    parseHex(tk[2], "last-index", s.id, path);
                const unsigned long type =
                    parseHex(tk[3], "type", s.id, path);
                if (tk.size() == 5)
                {
                    const unsigned long nd =
                        parseDec(tk[4], "node dimension", s.id, path);
                    if (nd != 3)
                        cfFatal("fluentCas: '" + path + "' node zone " +
                                std::to_string(zone) + " carries ND=" +
                                std::to_string(nd) + " - the reader is 3D");
                }
                if (zone == 0)
                {
                    if (first != 1)
                        cfFatal("fluentCas: '" + path + "' node declaration"
                                " must start at index 1");
                    d.nodeCount = last;
                    if (blocks.size() != 1)
                        cfFatal("fluentCas: '" + path + "' node declaration"
                                " must not carry a coordinate body");
                    break;
                }
                if (blocks.size() != 2)
                    cfFatal("fluentCas: '" + path + "' node zone " +
                            std::to_string(zone) + " must carry a coordinate"
                            " body");
                if (d.nodeCount > 0 && last > d.nodeCount)
                    cfFatal("fluentCas: '" + path + "' node zone " +
                            std::to_string(zone) + " spans [" +
                            std::to_string(first) + "," +
                            std::to_string(last) + "] but the (10 0)"
                            " declaration counts " +
                            std::to_string(d.nodeCount));
                const std::vector<std::string> body =
                    tokenize(blocks[1], s.id, path);
                const unsigned long count = last - first + 1;
                if (body.size() != 3 * count)
                    cfFatal("fluentCas: '" + path + "' node zone " +
                            std::to_string(zone) + " spans " +
                            std::to_string(count) + " nodes but its body"
                            " carries " + std::to_string(body.size()) +
                            " coordinate tokens (want 3 per node)");
                (void)type; // TGrid node types carry no whitelist here
                for (const std::string& t : body)
                    d.coords.push_back(parseDouble(t, "coordinate", s.id,
                                                   path));
                nodeIv.push_back({first, last, zone});
                break;
            }
            case 12: // cells
            {
                const std::vector<std::string> blocks =
                    splitBlocks(s.inner, s.id, path);
                if (blocks.size() != 1)
                    cfFatal("fluentCas: '" + path + "' section (12) must be"
                            " a single head block");
                const std::vector<std::string> tk =
                    tokenize(blocks[0], s.id, path);
                if (tk.size() != 5)
                    cfFatal("fluentCas: '" + path + "' cell head must be"
                            " (zone first last type element)");
                const unsigned long zone =
                    parseHex(tk[0], "zone-id", s.id, path);
                const unsigned long first =
                    parseHex(tk[1], "first-index", s.id, path);
                const unsigned long last =
                    parseHex(tk[2], "last-index", s.id, path);
                const unsigned long type =
                    parseHex(tk[3], "type", s.id, path);
                const unsigned long elem =
                    parseHex(tk[4], "element-type", s.id, path);
                if (zone == 0)
                {
                    d.cellCount = last;
                    break;
                }
                if (!cellZoneType(type))
                    cfFatal("fluentCas: '" + path + "' cell zone " +
                            std::to_string(zone) + " carries unknown type " +
                            std::to_string(type));
                if (!elementType(elem))
                    cfFatal("fluentCas: '" + path + "' cell zone " +
                            std::to_string(zone) + " carries unknown"
                            " element type " + std::to_string(elem));
                FluentCasZone z;
                z.id = zone;
                z.first = first;
                z.last = last;
                z.type = type;
                z.subType = elem;
                d.cellZones.push_back(z);
                cellIv.push_back({first, last, zone});
                break;
            }
            case 13: // faces
            {
                const std::vector<std::string> blocks =
                    splitBlocks(s.inner, s.id, path);
                if (blocks.empty())
                    cfFatal("fluentCas: '" + path + "' section (13) has no"
                            " head");
                const std::vector<std::string> tk =
                    tokenize(blocks[0], s.id, path);
                if (tk.size() != 5)
                    cfFatal("fluentCas: '" + path + "' face head must be"
                            " (zone first last bc face-type)");
                const unsigned long zone =
                    parseHex(tk[0], "zone-id", s.id, path);
                const unsigned long first =
                    parseHex(tk[1], "first-index", s.id, path);
                const unsigned long last =
                    parseHex(tk[2], "last-index", s.id, path);
                const unsigned long bc =
                    parseHex(tk[3], "bc-type", s.id, path);
                const unsigned long ft =
                    parseHex(tk[4], "face-type", s.id, path);
                if (zone == 0)
                {
                    d.faceCount = last;
                    if (blocks.size() != 1)
                        cfFatal("fluentCas: '" + path + "' face declaration"
                                " must not carry a body");
                    break;
                }
                if (!faceBcType(bc))
                    cfFatal("fluentCas: '" + path + "' face zone " +
                            std::to_string(zone) + " carries unknown bc"
                            " type " + std::to_string(bc));
                if (!faceType(ft))
                    cfFatal("fluentCas: '" + path + "' face zone " +
                            std::to_string(zone) + " carries unknown face"
                            " type " + std::to_string(ft));
                if (blocks.size() != 2)
                    cfFatal("fluentCas: '" + path + "' face zone " +
                            std::to_string(zone) + " must carry a"
                            " connectivity body");
                const std::vector<std::string> body =
                    tokenize(blocks[1], s.id, path);
                const unsigned long count = last - first + 1;
                // face widths: triangle 3 vertices + 2 cells, quad 4 + 2;
                // mixed faces carry their own face-type token first
                std::size_t want = 0;
                if (ft == 0)
                {
                    for (unsigned long f = 0; f < count; ++f)
                    {
                        if (want >= body.size())
                            break; // width mismatch reported below
                        const unsigned long per =
                            parseHex(body[want], "mixed face type", s.id,
                                     path);
                        if (per != 3 && per != 4)
                            cfFatal("fluentCas: '" + path + "' mixed face " +
                                    std::to_string(first + f) + " carries"
                                    " face type " + std::to_string(per));
                        want += 1 + per + 2;
                    }
                }
                else
                    want = static_cast<std::size_t>(count) * (ft + 2);
                if (body.size() != want)
                    cfFatal("fluentCas: '" + path + "' face zone " +
                            std::to_string(zone) + " spans " +
                            std::to_string(count) + " faces but its body"
                            " carries " + std::to_string(body.size()) +
                            " tokens (want " + std::to_string(want) + ")");
                // index range checks
                std::size_t k = 0;
                for (unsigned long f = 0; f < count; ++f)
                {
                    unsigned long per = ft;
                    if (ft == 0)
                        per = parseHex(body[k++], "mixed face type", s.id,
                                       path);
                    for (unsigned long v = 0; v < per; ++v)
                    {
                        const unsigned long node =
                            parseHex(body[k++], "vertex", s.id, path);
                        // when the (10 0) declaration has not been seen
                        // yet (it may follow the zones), the end-of-parse
                        // checks refuse a missing or exceeded declaration
                        if (node < 1 ||
                            (d.nodeCount > 0 && node > d.nodeCount))
                            cfFatal("fluentCas: '" + path + "' face " +
                                    std::to_string(first + f) +
                                    " references node " +
                                    std::to_string(node) +
                                    " outside the grid");
                    }
                    for (unsigned long c = 0; c < 2; ++c)
                    {
                        const unsigned long cell =
                            parseHex(body[k++], "cell", s.id, path);
                        if (d.cellCount > 0 && cell > d.cellCount)
                            cfFatal("fluentCas: '" + path + "' face " +
                                    std::to_string(first + f) +
                                    " references cell " +
                                    std::to_string(cell) +
                                    " outside the grid");
                    }
                }
                FluentCasZone z;
                z.id = zone;
                z.first = first;
                z.last = last;
                z.type = bc;
                z.subType = ft;
                d.faceZones.push_back(z);
                faceIv.push_back({first, last, zone});
                break;
            }
            case 18: // periodic shadow faces
            {
                const std::vector<std::string> blocks =
                    splitBlocks(s.inner, s.id, path);
                if (blocks.size() != 2)
                    cfFatal("fluentCas: '" + path + "' section (18) must be"
                            " a head plus a pair body");
                const std::vector<std::string> tk =
                    tokenize(blocks[0], s.id, path);
                if (tk.size() != 4)
                    cfFatal("fluentCas: '" + path + "' periodic head must be"
                            " (first last periodic-zone shadow-zone)");
                FluentCasPeriodic p;
                p.first = parseHex(tk[0], "first-pair", s.id, path);
                p.last = parseHex(tk[1], "last-pair", s.id, path);
                p.periodicZone = parseHex(tk[2], "periodic-zone", s.id, path);
                p.shadowZone = parseHex(tk[3], "shadow-zone", s.id, path);
                if (p.last < p.first)
                    cfFatal("fluentCas: '" + path + "' periodic pairs span"
                            " an empty interval");
                const std::vector<std::string> body =
                    tokenize(blocks[1], s.id, path);
                const unsigned long pairs = p.last - p.first + 1;
                if (body.size() != 2 * pairs)
                    cfFatal("fluentCas: '" + path + "' periodic section"
                            " spans " + std::to_string(pairs) +
                            " pairs but its body carries " +
                            std::to_string(body.size()) + " tokens");
                for (const std::string& t : body)
                    (void)parseHex(t, "face index", s.id, path);
                d.periodics.push_back(p);
                break;
            }
            case 39: // node-zone names (legacy) / 45: zone names
            case 45:
            {
                const std::vector<std::string> blocks =
                    splitBlocks(s.inner, s.id, path);
                for (const std::string& b : blocks)
                {
                    const std::vector<std::string> tk =
                        tokenize(b, s.id, path);
                    if (tk.size() < 2)
                        cfFatal("fluentCas: '" + path + "' zone-name block"
                                " must carry (id type [name])");
                    const unsigned long zid =
                        parseHex(tk[0], "zone-id", s.id, path);
                    const unsigned long ztype =
                        parseHex(tk[1], "zone-type", s.id, path);
                    // cell zone ids and face zone ids live in independent
                    // spaces; the zone-type field disambiguates which
                    // space a name belongs to (1 fluid / 17 solid are
                    // cell zones, everything else a face zone)
                    const bool isCell = (ztype == 1 || ztype == 17);
                    zoneNames[{zid, isCell}] =
                        tk.size() > 2 ? stripQuotes(tk[2]) : "";
                }
                break;
            }
            default:
                // forward-compatible skip (4 machine, 14/15 old zone
                // conditions, 37 variables, solver internals, ...)
                skip.push_back(s.id);
                break;
        }
    }

    if (d.dimension == 0)
        cfFatal("fluentCas: '" + path + "' carries no (2 ND) dimension"
                " section");
    // zone names may appear before or after the grid sections: back-fill
    // once the zones are known
    for (FluentCasZone& z : d.cellZones)
    {
        const auto it = zoneNames.find({z.id, true});
        z.name = it != zoneNames.end() ? it->second : "";
    }
    for (FluentCasZone& z : d.faceZones)
    {
        const auto it = zoneNames.find({z.id, false});
        z.name = it != zoneNames.end() ? it->second : "";
    }
    if (d.dimension != 3)
        cfFatal("fluentCas: '" + path + "' is " +
                std::to_string(d.dimension) + "D - the reader is 3D only");
    if (d.nodeCount == 0)
        cfFatal("fluentCas: '" + path + "' carries no (10 0) node"
                " declaration");
    if (d.cellCount == 0)
        cfFatal("fluentCas: '" + path + "' carries no (12 0) cell"
                " declaration");
    if (d.faceCount == 0)
        cfFatal("fluentCas: '" + path + "' carries no (13 0) face"
                " declaration");
    if (d.coords.size() != 3 * d.nodeCount)
        cfFatal("fluentCas: '" + path + "' node zones carry " +
                std::to_string(d.coords.size() / 3) + " nodes but the"
                " grid declares " + std::to_string(d.nodeCount));
    sortAndCheckIntervals(nodeIv, d.nodeCount, "node", path);
    sortAndCheckIntervals(cellIv, d.cellCount, "cell", path);
    sortAndCheckIntervals(faceIv, d.faceCount, "face", path);
    if (d.cellZones.empty())
        cfFatal("fluentCas: '" + path + "' carries no cell zone");
    if (d.faceZones.empty())
        cfFatal("fluentCas: '" + path + "' carries no face zone");

    // bounding box over the node coordinates
    d.bboxMin[0] = d.bboxMax[0] = d.coords[0];
    d.bboxMin[1] = d.bboxMax[1] = d.coords[1];
    d.bboxMin[2] = d.bboxMax[2] = d.coords[2];
    for (std::size_t i = 0; i + 2 < d.coords.size(); i += 3)
        for (int a = 0; a < 3; ++a)
        {
            d.bboxMin[a] = std::fmin(d.bboxMin[a], d.coords[i + a]);
            d.bboxMax[a] = std::fmax(d.bboxMax[a], d.coords[i + a]);
        }

    // de-duplicate ascending skip list
    std::sort(skip.begin(), skip.end());
    skip.erase(std::unique(skip.begin(), skip.end()), skip.end());
    d.skippedSections = skip;
    return d;
}

} // namespace cf
