#include "cf/fvm/EnSightWriter.h"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

void validateVariableName(const std::string& name, const polyMesh& mesh)
{
    if (name.empty())
        cfFatal("ensight: empty field name");
    if (name.size() > 19)
        cfFatal("ensight: field description '" + name
                + "' longer than 19 characters (EnSight Gold variable name limit)");
    if (name[0] >= '0' && name[0] <= '9')
        cfFatal("ensight: field description '" + name + "' must not start with a digit");
    for (const char c : name)
    {
        const bool ok = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z')
                        || (c >= '0' && c <= '9') || c == '_';
        if (!ok)
            cfFatal("ensight: field description '" + name
                    + "' contains a character reserved by the EnSight case format");
    }
    (void)mesh;
}

std::string baseName(const std::string& prefix)
{
    const std::size_t slash = prefix.find_last_of("/\\");
    return slash == std::string::npos ? prefix : prefix.substr(slash + 1);
}

void ensureOpen(const std::ofstream& out, const std::string& path, const char* what)
{
    if (!out) cfFatal(std::string("ensight: cannot open '") + path + "' for writing " + what);
}

} // namespace

void EnSightWriter::addCellScalar(const std::string& name, const Field<scalar>& values)
{
    if (static_cast<label>(values.size()) != mesh_.nCells())
        cfFatal("ensight: scalar '" + name + "' size mismatch");
    validateVariableName(name, mesh_);
    for (const auto& [existing, ptr] : scalars_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("ensight: duplicate field name '" + name + "'");
    }
    for (const auto& [existing, ptr] : vectors_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("ensight: duplicate field name '" + name + "'");
    }
    scalars_.emplace_back(name, &values);
}

void EnSightWriter::addCellVector(const std::string& name, const Field<Vector>& values)
{
    if (static_cast<label>(values.size()) != mesh_.nCells())
        cfFatal("ensight: vector '" + name + "' size mismatch");
    validateVariableName(name, mesh_);
    for (const auto& [existing, ptr] : scalars_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("ensight: duplicate field name '" + name + "'");
    }
    for (const auto& [existing, ptr] : vectors_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("ensight: duplicate field name '" + name + "'");
    }
    vectors_.emplace_back(name, &values);
}

void EnSightWriter::write(const std::string& prefix) const
{
    if (prefix.empty()) cfFatal("ensight: empty output prefix");
    const std::string base = baseName(prefix);
    const std::string geoPath = prefix + ".geo";
    const std::string casePath = prefix + ".case";

    // ---- geometry file: one unstructured part, nfaced polyhedral cells
    {
        std::ofstream geo(geoPath);
        ensureOpen(geo, geoPath, "geometry file");
        geo << std::setprecision(17);
        geo << "ChuanFlow EnSight Gold geometry\n";
        geo << "Generated from polyMesh cell-centred fields\n";
        geo << "node id off\n";
        geo << "element id off\n";
        geo << "part\n1\nFluid domain\n";
        geo << "coordinates\n";
        geo << mesh_.nPoints() << '\n';
        for (label p = 0; p < mesh_.nPoints(); ++p)
            geo << mesh_.points()[static_cast<std::size_t>(p)].x << '\n';
        for (label p = 0; p < mesh_.nPoints(); ++p)
            geo << mesh_.points()[static_cast<std::size_t>(p)].y << '\n';
        for (label p = 0; p < mesh_.nPoints(); ++p)
            geo << mesh_.points()[static_cast<std::size_t>(p)].z << '\n';

        geo << "nfaced\n";
        geo << mesh_.nCells() << '\n';
        const auto& cells = mesh_.cells();
        const auto& faces = mesh_.faces();
        const auto& owner = mesh_.owner();
        const auto& neighbour = mesh_.neighbour();

        // faces per cell
        for (const auto& cell : cells) geo << cell.size() << '\n';
        // nodes per face, element by element
        for (const auto& cell : cells)
        {
            for (const label f : cell)
            {
                geo << faces[static_cast<std::size_t>(f)].size() << '\n';
            }
        }
        // connectivity per face, oriented outward from the cell
        const auto& sf = mesh_.faceSf();
        for (std::size_t ci = 0; ci < cells.size(); ++ci)
        {
            const auto& cell = cells[ci];
            const auto cellIdx = static_cast<label>(ci);
            for (const label f : cell)
            {
                const auto fu = static_cast<std::size_t>(f);
                const auto& fv = faces[fu];
                // polyMesh keeps faceSf owner->neighbour (outward on boundary)
                // but the stored vertex ring is not oriented; compare the ring's
                // own right-hand normal with faceSf to decide whether to reverse.
                const Vector& v0 = mesh_.points()[static_cast<std::size_t>(fv[0])];
                Vector raw = Vector::zero();
                for (std::size_t i = 1; i + 1 < fv.size(); ++i)
                {
                    const Vector a = mesh_.points()[static_cast<std::size_t>(fv[i])] - v0;
                    const Vector b = mesh_.points()[static_cast<std::size_t>(fv[i + 1])] - v0;
                    raw += cross(a, b);
                }
                const bool keepOwner = dot(raw, sf[fu]) >= 0;
                bool forward = false;
                if (owner[fu] == cellIdx)
                    forward = keepOwner;
                else if (fu < static_cast<std::size_t>(neighbour.size())
                         && neighbour[fu] == cellIdx)
                    forward = !keepOwner;
                else
                    cfFatal("ensight: cell-face addressing is inconsistent");
                if (forward)
                {
                    for (const label v : fv) geo << (v + 1) << ' ';
                }
                else
                {
                    for (auto it = fv.rbegin(); it != fv.rend(); ++it)
                        geo << (*it + 1) << ' ';
                }
                geo << '\n';
            }
        }
        geo.flush();
        if (!geo) cfFatal("ensight: failed writing '" + geoPath + "'");
    }

    // ---- variable files, per element
    for (const auto& [name, values] : scalars_)
    {
        const std::string path = prefix + "_" + name + ".scl";
        std::ofstream out(path);
        ensureOpen(out, path, "scalar file");
        out << std::setprecision(17);
        out << "ChuanFlow scalar " << name << " per element\n";
        out << "part\n1\nnfaced\n";
        for (std::size_t i = 0; i < values->size(); ++i)
            out << (*values)[i] << '\n';
        out.flush();
        if (!out) cfFatal("ensight: failed writing '" + path + "'");
    }
    for (const auto& [name, values] : vectors_)
    {
        const std::string path = prefix + "_" + name + ".vec";
        std::ofstream out(path);
        ensureOpen(out, path, "vector file");
        out << std::setprecision(17);
        out << "ChuanFlow vector " << name << " per element\n";
        out << "part\n1\nnfaced\n";
        for (std::size_t i = 0; i < values->size(); ++i)
            out << (*values)[i].x << '\n';
        for (std::size_t i = 0; i < values->size(); ++i)
            out << (*values)[i].y << '\n';
        for (std::size_t i = 0; i < values->size(); ++i)
            out << (*values)[i].z << '\n';
        out.flush();
        if (!out) cfFatal("ensight: failed writing '" + path + "'");
    }

    // ---- case file
    {
        std::ofstream cs(casePath);
        ensureOpen(cs, casePath, "case file");
        cs << "FORMAT\n";
        cs << "type: ensight gold\n\n";
        cs << "GEOMETRY\n";
        cs << "model: " << base << ".geo\n\n";
        cs << "VARIABLE\n";
        for (const auto& [name, values] : scalars_)
        {
            (void)values;
            cs << "scalar per element: " << name << ' ' << base << '_' << name
               << ".scl\n";
        }
        for (const auto& [name, values] : vectors_)
        {
            (void)values;
            cs << "vector per element: " << name << ' ' << base << '_' << name
               << ".vec\n";
        }
        cs.flush();
        if (!cs) cfFatal("ensight: failed writing '" + casePath + "'");
    }
}

} // namespace cf
