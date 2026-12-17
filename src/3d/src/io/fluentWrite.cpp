#include "cf/fvm/FluentWriter.h"

#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

std::string hexUpper(std::uint64_t value)
{
    std::ostringstream os;
    os << std::uppercase << std::hex << value;
    return os.str();
}

void validateFieldName(const std::string& name)
{
    if (name.empty()) cfFatal("fluent: empty field name");
    for (const char c : name)
    {
        if (c == '"' || c == '\n' || c == '\r')
            cfFatal("fluent: field name '" + name + "' cannot be quoted in a comment");
    }
}

std::string schemeSymbol(const std::string& raw, const std::string& fallback)
{
    std::string out;
    out.reserve(raw.size());
    for (const char c : raw)
    {
        char lower = c;
        if (lower >= 'A' && lower <= 'Z') lower = static_cast<char>(lower - 'A' + 'a');
        const bool ok = (lower >= 'a' && lower <= 'z')
                        || (lower >= '0' && lower <= '9') || lower == '_'
                        || lower == '-' || lower == '.';
        out.push_back(ok ? lower : '_');
    }
    if (out.empty())
        out = fallback;
    else
    {
        const char f = out[0];
        if (!((f >= 'a' && f <= 'z') || f == '_' || f == '!'))
            out = "z_" + out;
    }
    // dots are not valid Scheme subsequent characters; keep the symbol simple
    for (char& c : out)
        if (c == '.') c = '_';
    return out;
}

struct FaceZone
{
    label id = 0;
    std::string type; // Fluent zone type word (Scheme symbol)
    std::string name; // unique Scheme symbol
    label bcType = 0;
    label first = 0; // 1-based
    label last = 0;  // 1-based inclusive
};

} // namespace

void FluentWriter::addCellScalar(const std::string& name, const Field<scalar>& values)
{
    if (static_cast<label>(values.size()) != mesh_.nCells())
        cfFatal("fluent: scalar '" + name + "' size mismatch");
    validateFieldName(name);
    for (const auto& [existing, ptr] : scalars_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("fluent: duplicate field name '" + name + "'");
    }
    for (const auto& [existing, ptr] : vectors_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("fluent: duplicate field name '" + name + "'");
    }
    scalars_.emplace_back(name, &values);
}

void FluentWriter::addCellVector(const std::string& name, const Field<Vector>& values)
{
    if (static_cast<label>(values.size()) != mesh_.nCells())
        cfFatal("fluent: vector '" + name + "' size mismatch");
    validateFieldName(name);
    for (const auto& [existing, ptr] : scalars_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("fluent: duplicate field name '" + name + "'");
    }
    for (const auto& [existing, ptr] : vectors_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("fluent: duplicate field name '" + name + "'");
    }
    vectors_.emplace_back(name, &values);
}

void FluentWriter::write(const std::string& prefix) const
{
    if (prefix.empty()) cfFatal("fluent: empty output prefix");
    const std::string casPath = prefix + ".cas";
    const std::string datPath = prefix + ".dat";
    const auto& mesh = mesh_;

    // ---- partition faces into zones: internal zone first, then boundary patches
    std::vector<FaceZone> zones;
    label nextZoneId = 2;
    if (mesh.nInternalFaces() > 0)
    {
        FaceZone z;
        z.id = nextZoneId++;
        z.type = "interior";
        z.name = "interior";
        z.bcType = 2;
        z.first = 1;
        z.last = mesh.nInternalFaces();
        zones.push_back(z);
    }
    std::set<std::string> usedNames;
    usedNames.insert("fluid");
    label expectedStart = mesh.nInternalFaces();
    for (const auto& patch : mesh.patches())
    {
        if (patch.start != expectedStart)
            cfFatal("fluent: patch layout is not contiguous at patch '" + patch.name + "'");
        if (patch.size < 0 || patch.start + patch.size > mesh.nFaces())
            cfFatal("fluent: patch '" + patch.name + "' lies outside the face list");
        expectedStart = patch.start + patch.size;
        if (patch.size == 0) continue;

        FaceZone z;
        z.id = nextZoneId++;
        z.first = patch.start + 1;
        z.last = patch.start + patch.size;
        if (patch.type == "wall")
        {
            z.type = "wall";
            z.bcType = 3;
        }
        else if (patch.type == "symmetry" || patch.type == "empty")
        {
            z.type = "symmetry";
            z.bcType = 7;
        }
        else if (patch.type == "inlet")
        {
            z.type = "velocity-inlet";
            z.bcType = 10;
        }
        else if (patch.type == "outlet")
        {
            z.type = "pressure-outlet";
            z.bcType = 5;
        }
        else if (patch.type == "cyclic")
        {
            z.type = "interface";
            z.bcType = 24;
        }
        else
        {
            z.type = "symmetry";
            z.bcType = 7;
        }
        std::string name = schemeSymbol(patch.name, "zone");
        if (usedNames.count(name))
            name += "_" + std::to_string(z.id);
        usedNames.insert(name);
        z.name = name;
        zones.push_back(z);
    }
    if (expectedStart != mesh.nFaces())
        cfFatal("fluent: patches do not cover every boundary face");

    // ---- .cas
    {
        std::ofstream cas(casPath);
        if (!cas) cfFatal("fluent: cannot open '" + casPath + "' for writing case");
        cas << std::setprecision(17);
        cas << "(0 \"ChuanFlow Fluent ASCII case\")\n";
        cas << "(1 \"ChuanFlow legacy Fluent case writer\")\n";
        cas << "(2 3)\n";

        cas << "(10 (0 1 " << hexUpper(static_cast<std::uint64_t>(mesh.nPoints()))
            << " 0))\n";
        cas << "(10 (1 1 " << hexUpper(static_cast<std::uint64_t>(mesh.nPoints()))
            << " 1 3)(\n";
        for (label p = 0; p < mesh.nPoints(); ++p)
        {
            const Vector& v = mesh.points()[static_cast<std::size_t>(p)];
            cas << v.x << ' ' << v.y << ' ' << v.z << '\n';
        }
        cas << "))\n";

        cas << "(12 (0 1 " << hexUpper(static_cast<std::uint64_t>(mesh.nCells()))
            << " 0))\n";
        cas << "(12 (1 1 " << hexUpper(static_cast<std::uint64_t>(mesh.nCells()))
            << " 1 7))\n";

        cas << "(13 (0 1 " << hexUpper(static_cast<std::uint64_t>(mesh.nFaces()))
            << " 5))\n";
        const auto& faces = mesh.faces();
        const auto& owner = mesh.owner();
        const auto& neighbour = mesh.neighbour();
        const auto writeFace = [&](label f) {
            const auto fu = static_cast<std::size_t>(f);
            const auto& fv = faces[fu];
            // polyMesh stores an arbitrary vertex ring but faceSf points
            // owner->neighbour; reverse the ring when its right-hand normal
            // points the other way so the Fluent c1-side rule holds.
            const Vector& v0 = mesh.points()[static_cast<std::size_t>(fv[0])];
            Vector raw = Vector::zero();
            for (std::size_t i = 1; i + 1 < fv.size(); ++i)
            {
                const Vector a = mesh.points()[static_cast<std::size_t>(fv[i])] - v0;
                const Vector b = mesh.points()[static_cast<std::size_t>(fv[i + 1])] - v0;
                raw += cross(a, b);
            }
            const bool forward = dot(raw, mesh.faceSf()[fu]) >= 0;
            cas << hexUpper(static_cast<std::uint64_t>(fv.size()));
            if (forward)
            {
                for (const label v : fv)
                    cas << ' ' << hexUpper(static_cast<std::uint64_t>(v + 1));
            }
            else
            {
                for (auto it = fv.rbegin(); it != fv.rend(); ++it)
                    cas << ' ' << hexUpper(static_cast<std::uint64_t>(*it + 1));
            }
            cas << ' ' << hexUpper(static_cast<std::uint64_t>(owner[fu] + 1));
            const std::uint64_t c1 = fu < static_cast<std::size_t>(neighbour.size())
                                         ? static_cast<std::uint64_t>(neighbour[fu] + 1)
                                         : 0;
            cas << ' ' << hexUpper(c1) << '\n';
        };
        for (const FaceZone& z : zones)
        {
            cas << "(13 (" << hexUpper(static_cast<std::uint64_t>(z.id)) << ' '
                << hexUpper(static_cast<std::uint64_t>(z.first)) << ' '
                << hexUpper(static_cast<std::uint64_t>(z.last)) << ' '
                << hexUpper(static_cast<std::uint64_t>(z.bcType)) << " 5)(\n";
            for (label f = z.first - 1; f <= z.last - 1; ++f) writeFace(f);
            cas << "))\n";
        }

        // zone declarations: cell zone 1 is fluid, face zones follow
        cas << "(39 (1 fluid fluid 1)())\n";
        for (const FaceZone& z : zones)
            cas << "(39 (" << z.id << ' ' << z.type << ' ' << z.name << " 1)())\n";
        cas.flush();
        if (!cas) cfFatal("fluent: failed writing '" + casPath + "'");
    }

    // ---- field subsection ids: p->1, U->2, T->5, everything else from 100
    struct Entry
    {
        std::string name;
        int id = 0;
        int size = 1;
        enum Kind { ScalarKind, VectorKind } kind = ScalarKind;
        const Field<scalar>* scalar = nullptr;
        const Field<Vector>* vector = nullptr;
    };
    std::vector<Entry> entries;
    std::set<int> usedIds;
    const auto reserve = [&](const std::string& name, int wanted, int& out) {
        if (name == "p" || name == "pressure")
        {
            if (usedIds.count(1)) cfFatal("fluent: duplicate pressure field name");
            out = 1;
            usedIds.insert(1);
            return true;
        }
        if (name == "U" || name == "velocity")
        {
            if (usedIds.count(2)) cfFatal("fluent: duplicate velocity field name");
            out = 2;
            usedIds.insert(2);
            return true;
        }
        if (name == "T" || name == "temperature")
        {
            if (usedIds.count(5)) cfFatal("fluent: duplicate temperature field name");
            out = 5;
            usedIds.insert(5);
            return true;
        }
        (void)wanted;
        return false;
    };
    for (const auto& [name, values] : scalars_)
    {
        Entry e;
        e.name = name;
        e.kind = Entry::ScalarKind;
        e.scalar = values;
        e.size = 1;
        int id = 0;
        if (reserve(name, 1, id)) e.id = id;
        entries.push_back(e);
    }
    for (const auto& [name, values] : vectors_)
    {
        Entry e;
        e.name = name;
        e.kind = Entry::VectorKind;
        e.vector = values;
        e.size = 3;
        int id = 0;
        if (reserve(name, 3, id)) e.id = id;
        entries.push_back(e);
    }
    int nextId = 100;
    for (Entry& e : entries)
    {
        if (e.id != 0) continue;
        while (usedIds.count(nextId)) ++nextId;
        e.id = nextId++;
        usedIds.insert(e.id);
    }

    // ---- .dat
    {
        std::ofstream dat(datPath);
        if (!dat) cfFatal("fluent: cannot open '" + datPath + "' for writing data");
        dat << std::setprecision(17);
        dat << "(0 \"ChuanFlow Fluent ASCII data\")\n";
        dat << "(1 \"ChuanFlow legacy Fluent data writer\")\n";
        for (const Entry& e : entries)
        {
            dat << "(0 \"ChuanFlow field " << e.name << " subsection " << e.id
                << " size " << e.size << "\")\n";
        }
        for (const Entry& e : entries)
        {
            dat << "(300 (" << e.id << " 1 " << e.size << " 0 0 1 "
                << mesh.nCells() << ") (\n";
            if (e.kind == Entry::ScalarKind)
            {
                for (std::size_t i = 0; i < e.scalar->size(); ++i)
                    dat << (*e.scalar)[i] << '\n';
            }
            else
            {
                for (std::size_t i = 0; i < e.vector->size(); ++i)
                {
                    const Vector& v = (*e.vector)[i];
                    dat << v.x << ' ' << v.y << ' ' << v.z << '\n';
                }
            }
            dat << "))\n";
        }
        dat.flush();
        if (!dat) cfFatal("fluent: failed writing '" + datPath + "'");
    }
}

} // namespace cf
