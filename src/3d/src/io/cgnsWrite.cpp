#include "cf/fvm/CgnsWriter.h"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

// ADF (CGNS "Advanced Data Format") container constants, mirroring the
// reference src/adf/ADF_internals.c. All integers/pointers in the file are
// ASCII decimal/hex text; the payloads themselves are little-endian binary.
constexpr std::uint64_t DISK_BLOCK_SIZE = 4096;
constexpr std::uint64_t FILE_HEADER_SIZE = 186;
constexpr std::uint64_t FREE_CHUNK_TABLE_SIZE = 80;
constexpr std::uint64_t NODE_HEADER_SIZE = 246;
constexpr std::uint64_t ROOT_NODE_OFFSET = FILE_HEADER_SIZE + FREE_CHUNK_TABLE_SIZE;
constexpr std::uint64_t TAG_SIZE = 4;
constexpr std::uint64_t PTR_SIZE = 12;
constexpr std::uint64_t NAME_LENGTH = 32;
constexpr std::uint64_t MAX_DIMENSIONS = 12;
constexpr std::int64_t BLANK_POINTER = -1;

const unsigned char ADF_WHAT_BYTES[] = {
    0xc0, 0xa8, 0xa3, 0xa9, 'A', 'D', 'F', ' ', 'D', 'a', 't', 'a', 'b', 'a',
    's', 'e', ' ', 'V', 'e', 'r', 's', 'i', 'o', 'n', ' ', 'A', '0', '2',
    '0', '1', '1', '>'};
const std::string ADF_WHAT_STRING(reinterpret_cast<const char*>(ADF_WHAT_BYTES),
                                  sizeof(ADF_WHAT_BYTES));

std::string hexPtr(std::int64_t pos)
{
    char buf[16];
    if (pos == BLANK_POINTER)
    {
        std::snprintf(buf, sizeof(buf), "%08X%04X", 0, static_cast<unsigned>(DISK_BLOCK_SIZE));
        return std::string(buf);
    }
    const std::uint64_t block = static_cast<std::uint64_t>(pos) / DISK_BLOCK_SIZE;
    const std::uint64_t off = static_cast<std::uint64_t>(pos) % DISK_BLOCK_SIZE;
    std::snprintf(buf, sizeof(buf), "%08X%04X", static_cast<unsigned>(block),
                  static_cast<unsigned>(off));
    return std::string(buf);
}

std::string hex8(std::uint64_t v)
{
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%08X", static_cast<unsigned>(v));
    return std::string(buf);
}

std::string fixedText(const std::string& text, std::size_t length, const char* what)
{
    if (text.size() > length)
    {
        cfFatal(std::string("cgns: ") + what + " '" + text + "' longer than "
                + std::to_string(length) + " characters");
    }
    std::string out = text;
    out.resize(length, ' ');
    return out;
}

struct AdfNode
{
    std::string name;
    std::string label;
    std::string dtype = "MT";
    std::vector<std::uint32_t> dims;
    std::vector<unsigned char> payload;
    std::vector<AdfNode> children;

    static AdfNode mt(const std::string& n, const std::string& l)
    {
        AdfNode node;
        node.name = n;
        node.label = l;
        return node;
    }

    static AdfNode text(const std::string& n, const std::string& l, const std::string& v)
    {
        AdfNode node;
        node.name = n;
        node.label = l;
        node.dtype = "C1";
        node.dims.push_back(static_cast<std::uint32_t>(v.size()));
        node.payload.assign(v.begin(), v.end());
        return node;
    }

    static AdfNode i4(const std::string& n, const std::string& l,
                      const std::vector<std::int32_t>& v)
    {
        AdfNode node;
        node.name = n;
        node.label = l;
        node.dtype = "I4";
        node.dims.push_back(static_cast<std::uint32_t>(v.size()));
        node.payload.resize(v.size() * sizeof(std::int32_t));
        for (std::size_t i = 0; i < v.size(); ++i)
            std::memcpy(node.payload.data() + i * 4, &v[i], 4);
        return node;
    }

    static AdfNode r4(const std::string& n, const std::string& l,
                      const std::vector<float>& v)
    {
        AdfNode node;
        node.name = n;
        node.label = l;
        node.dtype = "R4";
        node.dims.push_back(static_cast<std::uint32_t>(v.size()));
        node.payload.resize(v.size() * sizeof(float));
        for (std::size_t i = 0; i < v.size(); ++i)
            std::memcpy(node.payload.data() + i * 4, &v[i], 4);
        return node;
    }

    static AdfNode r8(const std::string& n, const std::string& l,
                      const std::vector<double>& v)
    {
        AdfNode node;
        node.name = n;
        node.label = l;
        node.dtype = "R8";
        node.dims.push_back(static_cast<std::uint32_t>(v.size()));
        node.payload.resize(v.size() * sizeof(double));
        for (std::size_t i = 0; i < v.size(); ++i)
            std::memcpy(node.payload.data() + i * 8, &v[i], 8);
        return node;
    }

    AdfNode& add(AdfNode child)
    {
        children.push_back(std::move(child));
        return children.back();
    }
};

class AdfWriter
{
public:
    AdfWriter()
    {
        buf_.assign(static_cast<std::size_t>(ROOT_NODE_OFFSET), 0);
        eof_ = static_cast<std::int64_t>(ROOT_NODE_OFFSET) - 1;
    }

    std::vector<unsigned char> finish(const AdfNode& root)
    {
        const std::uint64_t rootPos = emit(root);
        if (rootPos != ROOT_NODE_OFFSET)
            cfFatal("cgns: internal ADF error, root node is not at the root offset");

        char dateBuf[64];
        std::time_t now = std::time(nullptr);
        std::tm tmv{};
#ifdef _WIN32
        localtime_s(&tmv, &now);
#else
        localtime_r(&now, &tmv);
#endif
        std::strftime(dateBuf, sizeof(dateBuf), "%a %b %d %H:%M:%S %Y", &tmv);
        const std::string date = fixedText(dateBuf, 28, "date");
        const std::string sizes = "010204040408080808080808";

        std::string header;
        header.reserve(static_cast<std::size_t>(FILE_HEADER_SIZE));
        header += ADF_WHAT_STRING;
        header += "AdF0";
        header += date;
        header += "AdF1";
        header += date;
        header += "AdF2";
        header += "LL";
        header += "AdF3";
        header += sizes;
        header += "AdF4";
        header += hexPtr(static_cast<std::int64_t>(ROOT_NODE_OFFSET));
        header += hexPtr(eof_);
        header += hexPtr(static_cast<std::int64_t>(FILE_HEADER_SIZE));
        header += hexPtr(BLANK_POINTER);
        header += "AdF5";
        if (header.size() != FILE_HEADER_SIZE)
            cfFatal("cgns: internal ADF error, bad file header size");

        std::string freeTable = "fCbt";
        for (int i = 0; i < 6; ++i) freeTable += hexPtr(BLANK_POINTER);
        freeTable += "Fcte";
        if (freeTable.size() != FREE_CHUNK_TABLE_SIZE)
            cfFatal("cgns: internal ADF error, bad free table size");

        put(0, header.data(), header.size());
        put(FILE_HEADER_SIZE, freeTable.data(), freeTable.size());

        while (buf_.size() % DISK_BLOCK_SIZE != 0) buf_.push_back(0);
        return buf_;
    }

private:
    std::uint64_t alloc(std::size_t size)
    {
        const std::uint64_t eofU = static_cast<std::uint64_t>(eof_);
        const std::uint64_t eofBlock = eofU / DISK_BLOCK_SIZE;
        const std::uint64_t eofOff = eofU % DISK_BLOCK_SIZE;
        std::uint64_t pos = eofU + 1;
        if (eofOff != DISK_BLOCK_SIZE - 1 && eofOff + size >= DISK_BLOCK_SIZE
            && size <= DISK_BLOCK_SIZE)
        {
            pos = (eofBlock + 1) * DISK_BLOCK_SIZE;
        }
        if (pos > buf_.size())
        {
            // bytes skipped to start on a fresh block are padded with 'z'
            buf_.resize(static_cast<std::size_t>(pos), static_cast<unsigned char>('z'));
        }
        const std::size_t needed = static_cast<std::size_t>(pos + size);
        if (needed > buf_.size()) buf_.resize(needed, 0);
        eof_ = static_cast<std::int64_t>(pos + size - 1);
        return pos;
    }

    void put(std::uint64_t pos, const void* data, std::size_t len)
    {
        if (pos + len > buf_.size())
            cfFatal("cgns: internal ADF error, write past end of buffer");
        std::memcpy(buf_.data() + pos, data, len);
    }

    void put(const std::string& s, std::uint64_t pos)
    {
        put(pos, s.data(), s.size());
    }

    std::uint64_t emit(const AdfNode& node)
    {
        const std::uint64_t pos = alloc(NODE_HEADER_SIZE);

        // ---- data chunk (single DaTa/dEnD block; no DCtb needed)
        std::uint64_t dataPos = static_cast<std::uint64_t>(BLANK_POINTER);
        std::string chunkCount = "0000";
        if (node.dtype != "MT" && !node.payload.empty())
        {
            const std::size_t size = TAG_SIZE + PTR_SIZE + node.payload.size() + TAG_SIZE;
            dataPos = alloc(size);
            const std::uint64_t end = dataPos + TAG_SIZE + PTR_SIZE + node.payload.size();
            const std::string head = "DaTa" + hexPtr(static_cast<std::int64_t>(end));
            put(dataPos, head.data(), head.size());
            put(dataPos + TAG_SIZE + PTR_SIZE, node.payload.data(), node.payload.size());
            put(dataPos + TAG_SIZE + PTR_SIZE + node.payload.size(), "dEnD", TAG_SIZE);
            chunkCount = "0001";
        }

        // ---- children first, then their sub-node table
        std::vector<std::uint64_t> childPos;
        childPos.reserve(node.children.size());
        for (const AdfNode& c : node.children) childPos.push_back(emit(c));

        std::uint64_t subPos = static_cast<std::uint64_t>(BLANK_POINTER);
        if (!node.children.empty())
        {
            const std::size_t n = node.children.size();
            const std::size_t size = TAG_SIZE + PTR_SIZE + n * (NAME_LENGTH + PTR_SIZE) + TAG_SIZE;
            subPos = alloc(size);
            const std::uint64_t end = subPos + size - TAG_SIZE;
            std::string table = "SNTb";
            table += hexPtr(static_cast<std::int64_t>(end));
            for (std::size_t i = 0; i < n; ++i)
            {
                table += fixedText(node.children[i].name, NAME_LENGTH, "node name");
                table += hexPtr(static_cast<std::int64_t>(childPos[i]));
            }
            table += "snTE";
            put(subPos, table.data(), table.size());
        }

        // ---- header
        const std::string dtype = node.dtype;
        if (node.dims.size() > MAX_DIMENSIONS)
            cfFatal("cgns: node '" + node.name + "' has more than 12 dimensions");

        std::string dimField;
        for (std::uint32_t d : node.dims) dimField += hex8(d);
        for (std::size_t i = node.dims.size(); i < MAX_DIMENSIONS; ++i)
            dimField += "00000000";

        char ndimsBuf[8];
        std::snprintf(ndimsBuf, sizeof(ndimsBuf), "%02X",
                      static_cast<unsigned>(node.dims.size()));
        char nchunkBuf[8];
        std::snprintf(nchunkBuf, sizeof(nchunkBuf), "%04X",
                      static_cast<unsigned>(std::stoul(chunkCount, nullptr, 16)));

        const std::string subCount = hex8(node.children.size());
        std::string header;
        header.reserve(static_cast<std::size_t>(NODE_HEADER_SIZE));
        header += "NoDe";
        header += fixedText(node.name, NAME_LENGTH, "node name");
        header += fixedText(node.label, NAME_LENGTH, "node label");
        header += subCount;
        header += subCount;
        header += hexPtr(static_cast<std::int64_t>(subPos));
        header += fixedText(node.dtype == "MT" ? std::string("MT") : dtype,
                            NAME_LENGTH, "data type");
        header += ndimsBuf;
        header += dimField;
        header += nchunkBuf;
        header += hexPtr(static_cast<std::int64_t>(dataPos));
        header += "TaiL";
        if (header.size() != NODE_HEADER_SIZE)
            cfFatal("cgns: internal ADF error, bad node header size");
        put(pos, header.data(), header.size());
        return pos;
    }

    std::vector<unsigned char> buf_;
    std::int64_t eof_ = 0;
};

AdfNode makeFieldArray(const std::string& name, const Field<scalar>& values)
{
    std::vector<double> data(values.size());
    for (std::size_t i = 0; i < values.size(); ++i) data[i] = values[i];
    return AdfNode::r8(name, "DataArray_t", data);
}

} // namespace

void CgnsWriter::addCellScalar(const std::string& name, const Field<scalar>& values)
{
    if (static_cast<label>(values.size()) != mesh_.nCells())
        cfFatal("cgns: scalar '" + name + "' size mismatch");
    if (name.empty()) cfFatal("cgns: empty scalar field name");
    for (const auto& [existing, ptr] : scalars_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("cgns: duplicate field name '" + name + "'");
    }
    for (const auto& [existing, ptr] : vectors_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("cgns: duplicate field name '" + name + "'");
    }
    scalars_.emplace_back(name, &values);
}

void CgnsWriter::addCellVector(const std::string& name, const Field<Vector>& values)
{
    if (static_cast<label>(values.size()) != mesh_.nCells())
        cfFatal("cgns: vector '" + name + "' size mismatch");
    if (name.empty()) cfFatal("cgns: empty vector field name");
    for (const auto& [existing, ptr] : scalars_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("cgns: duplicate field name '" + name + "'");
    }
    for (const auto& [existing, ptr] : vectors_)
    {
        (void)ptr;
        if (existing == name)
            cfFatal("cgns: duplicate field name '" + name + "'");
    }
    vectors_.emplace_back(name, &values);
}

void CgnsWriter::write(const std::string& path) const
{
    AdfNode root = AdfNode::mt("ADF MotherNode", "Root Node of ADF File");
    root.children.push_back(AdfNode::r4("CGNSLibraryVersion", "CGNSLibraryVersion_t",
                                        {3.4f}));

    AdfNode base = AdfNode::i4("Base", "CGNSBase_t", {3, 3});
    AdfNode zone = AdfNode::i4("Zone1", "Zone_t",
                               {static_cast<std::int32_t>(mesh_.nPoints()),
                                static_cast<std::int32_t>(mesh_.nCells()), 0});
    zone.add(AdfNode::text("ZoneType", "ZoneType_t", "Unstructured"));

    AdfNode grid = AdfNode::mt("GridCoordinates", "GridCoordinates_t");
    std::vector<double> xs(static_cast<std::size_t>(mesh_.nPoints()));
    std::vector<double> ys(static_cast<std::size_t>(mesh_.nPoints()));
    std::vector<double> zs(static_cast<std::size_t>(mesh_.nPoints()));
    for (label p = 0; p < mesh_.nPoints(); ++p)
    {
        const Vector& v = mesh_.points()[static_cast<std::size_t>(p)];
        xs[static_cast<std::size_t>(p)] = v.x;
        ys[static_cast<std::size_t>(p)] = v.y;
        zs[static_cast<std::size_t>(p)] = v.z;
    }
    grid.add(AdfNode::r8("CoordinateX", "DataArray_t", xs));
    grid.add(AdfNode::r8("CoordinateY", "DataArray_t", ys));
    grid.add(AdfNode::r8("CoordinateZ", "DataArray_t", zs));
    zone.add(std::move(grid));

    AdfNode solution = AdfNode::mt("FlowSolution", "FlowSolution_t");
    solution.add(AdfNode::text("GridLocation", "GridLocation_t", "CellCenter"));
    for (const auto& [name, values] : scalars_)
    {
        if (name == "GridLocation")
            cfFatal("cgns: field name 'GridLocation' clashes with the SIDS node");
        solution.add(makeFieldArray(name, *values));
    }
    for (const auto& [name, values] : vectors_)
    {
        const std::string names[3] = {name + "X", name + "Y", name + "Z"};
        for (int comp = 0; comp < 3; ++comp)
        {
            std::vector<double> data(values->size());
            for (std::size_t i = 0; i < values->size(); ++i)
            {
                const Vector& v = (*values)[i];
                data[i] = comp == 0 ? v.x : (comp == 1 ? v.y : v.z);
            }
            solution.add(AdfNode::r8(names[comp], "DataArray_t", data));
        }
    }
    zone.add(std::move(solution));
    base.add(std::move(zone));
    root.add(std::move(base));

    AdfWriter writer;
    const std::vector<unsigned char> image = writer.finish(root);

    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out)
        cfFatal("cgns: cannot open '" + path + "' for writing");
    out.write(reinterpret_cast<const char*>(image.data()),
              static_cast<std::streamsize>(image.size()));
    if (!out)
        cfFatal("cgns: failed writing '" + path + "'");
}

} // namespace cf
