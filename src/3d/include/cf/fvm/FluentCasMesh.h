#pragma once

#include <string>
#include <vector>

namespace cf
{

/// Fluent legacy ASCII case-file grid reader (5.735 CASREAD, skeleton).
///
/// Parses the scheme-like section structure of a Fluent legacy ASCII
/// `.cas` / `.msh` grid file (ANSYS Fluent User's Guide B.2 "Legacy Case
/// and Data File Formats", identical to the TGrid mesh-file appendix; the
/// same section numbering the STAR-CCM+ importer documents):
///
///   (0 "comment")                 comment (anywhere)
///   (1 "program")                 header history
///   (2 ND)                        grid dimension, ND = 2 | 3
///   (4 ...)                       machine-dependent data (skipped)
///   (10 (0 1 <n> 1 ND))           node-count declaration, no body
///   (10 (zone first last type [ND])(x y z ...))  node zone, hex indices
///   (12 (0 1 <n> 0 0))            cell-count declaration
///   (12 (zone first last type elem))  cell zone: 1 fluid, 17 solid;
///                                     elem 0 mixed 1 tri 2 quad 3 tet
///                                     4 hex 5 wedge 6 pyramid, no body
///   (13 (0 1 <n> 0 0))            face-count declaration
///   (13 (zone first last bc face)(v0 v1 v2 c0 c1 ...))  face zone;
///                                     bc 2 interior 3 wall 4 pressure-inlet
///                                     5 pressure-outlet 7 symmetry
///                                     8 periodic-shadow 9 far-field
///                                     10 velocity-inlet 12 periodic
///                                     14 porous-jump 20 mass-flow-inlet
///                                     24 interface 31 parent 36 outflow
///                                     37 axis; face type 3 tri 4 quad
///                                     (0 mixed = per-face type prefix,
///                                     2 line is a 2D artifact - refused)
///   (18 (first last pzone szone)(f0a f0b f1a f1b ...))  periodic shadow
///                                     face pairs
///   (39 (id type name)) / (45 (id type name))  zone-name sections
///
/// Every index/token in the section heads and the connectivity bodies is
/// hexadecimal (ND alone is decimal, and coordinates are e-format
/// doubles); both upper- and lower-case hex are accepted. Sections the
/// skeleton recognises but does not consume (machine data, old-style zone
/// conditions, solver variables, ...) are skipped and reported; the
/// format itself allows forward-compatible additions. Binary sections
/// (20xx / 30xx) are refused loudly - the skeleton reads ASCII only.
///
/// The skeleton validates structure, counts, index ranges and zone
/// coverage, and reports the grid summary; it does not yet build a
/// polyMesh (faces are checked and discarded) - that is the next
/// increment, together with MeshLoader `format fluent-cas` wiring.
struct FluentCasZone
{
    unsigned long id = 0;     // zone number (hex in the file)
    unsigned long first = 0;  // first entity index (hex, 1-based)
    unsigned long last = 0;   // last entity index (hex, inclusive)
    unsigned long type = 0;   // zone type (hex): fluid/solid or the bc type
    unsigned long subType = 0;// element type (12) or face type (13); 0 when n/a
    std::string name;         // from (39)/(45) when declared, else empty
};

struct FluentCasPeriodic
{
    unsigned long first = 0;  // first periodic-pair index (hex)
    unsigned long last = 0;   // last periodic-pair index (hex, inclusive)
    unsigned long periodicZone = 0;
    unsigned long shadowZone = 0;
};

struct FluentCasData
{
    std::string header;              // first (1 "...") text, empty if none
    int dimension = 0;               // (2 ND), must be 3
    unsigned long nodeCount = 0;     // the (10 0) declaration
    unsigned long cellCount = 0;     // the (12 0) declaration
    unsigned long faceCount = 0;     // the (13 0) declaration
    std::vector<double> coords;      // nodeCount xyz triplets, node-major
    std::vector<FluentCasZone> cellZones;
    std::vector<FluentCasZone> faceZones;
    std::vector<FluentCasPeriodic> periodics;
    std::vector<int> skippedSections;// recognised-but-skipped section ids,
                                     // de-duplicated ascending
    // bbox: parse() fills these from the node coordinates
    double bboxMin[3] = {0.0, 0.0, 0.0};
    double bboxMax[3] = {0.0, 0.0, 0.0};
};

class FluentCasMesh
{
public:
    /// Parse one legacy ASCII .cas / .msh grid file. Any structural
    /// violation, count mismatch, out-of-range index, unknown zone type or
    /// binary section throws (the loud-refusal contract).
    static FluentCasData parse(const std::string& path);

    /// The zone/type name tables the report prints; nullptr for a value
    /// outside the format's whitelist (parse() refuses those anyway).
    static const char* cellZoneTypeName(unsigned long t);   // 1 fluid, 17 solid
    static const char* elementTypeName(unsigned long t);    // 0..6
    static const char* faceBcTypeName(unsigned long t);     // boundary types
    static const char* faceTypeName(unsigned long t);       // 0/3/4
};

} // namespace cf
