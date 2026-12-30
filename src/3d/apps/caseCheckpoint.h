#pragma once

// Shared checkpoint grammar for the 3D field apps (§5.717 / P1-5):
//   checkpoint { prefix "cp"; every 10; restartFrom "cp_000005.chk"; }
//
// Every transient field solver uses the same cf::Checkpoint container, the
// same three keys, and the same header validation (dimension, nCells, nFaces,
// app name) so a checkpoint from one solver cannot be silently fed to another
// or to a different mesh. Each app saves its own conserved/history arrays and
// validates its own physics switches; the helpers here keep the boilerplate
// identical rather than inventing per-app dialects.
#include <iomanip>
#include <sstream>
#include <string>

#include "cf/common/Checkpoint.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Field.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{
namespace app
{

struct CheckpointConfig
{
    bool on = false;
    std::string prefix;
    std::string restartFrom;
    long long every = 1;

    static CheckpointConfig parse(const Dictionary& caseDict, const char* app)
    {
        CheckpointConfig c;
        if (!caseDict.has("checkpoint")) return c;
        c.on = true;
        const Dictionary& d = caseDict.getDict("checkpoint");
        for (const std::string& k : d.keys())
            if (k != "prefix" && k != "every" && k != "restartFrom")
                cfFatal(std::string(app) + " checkpoint: unknown key '" + k + "'");
        c.prefix = d.getWordOr("prefix", "");
        c.restartFrom = d.getWordOr("restartFrom", "");
        if (d.has("every"))
        {
            const scalar ev = d.getScalar("every");
            if (!(ev >= 1.0) || ev != std::floor(ev))
                cfFatal(std::string(app) + " checkpoint: every must be a positive integer");
            c.every = static_cast<long long>(ev);
        }
        if (d.has("every") && c.prefix.empty())
            cfFatal(std::string(app) + " checkpoint: every requires prefix");
        if (c.prefix.empty() && c.restartFrom.empty())
            cfFatal(std::string(app) + " checkpoint: needs prefix or restartFrom");
        return c;
    }
};

inline std::string checkpointFileName(const std::string& prefix, long long step)
{
    std::ostringstream os;
    os << prefix << '_' << std::setw(6) << std::setfill('0') << step << ".chk";
    return os.str();
}

inline void checkpointHeader(Checkpoint& cp, const polyMesh& mesh,
                             const std::string& app, const Schemes* schemes = nullptr)
{
    cp.setMeta("dimension", "3");
    cp.setMeta("app", app);
    cp.setInteger("nCells", mesh.nCells());
    cp.setInteger("nFaces", mesh.nFaces());
    if (schemes) cp.setMeta("ddt", schemes->ddt);
}

inline void checkpointValidate(const Checkpoint& cp, const polyMesh& mesh,
                               const std::string& app, const char* label)
{
    if (cp.metaString("dimension") != "3")
        cfFatal(std::string(label) + " checkpoint: expected a 3D checkpoint, got '"
                + cp.metaString("dimension") + "'");
    if (!cp.hasMeta("app") || cp.metaString("app") != app)
        cfFatal(std::string(label) + " checkpoint: expected app '" + app
                + "', got '" + cp.metaStringOr("app", "(none)") + "'");
    if (cp.integer("nCells") != mesh.nCells()
        || cp.integer("nFaces") != mesh.nFaces())
        cfFatal(std::string(label) + " checkpoint: mesh mismatch (file "
                + std::to_string(cp.integer("nCells")) + " cells / "
                + std::to_string(cp.integer("nFaces")) + " faces, case "
                + std::to_string(mesh.nCells()) + " / "
                + std::to_string(mesh.nFaces()) + ")");
}

inline std::vector<scalar> cpScalarArray(const Checkpoint& cp, const std::string& name,
                                         std::size_t expected, const char* label)
{
    std::vector<scalar> v = cp.scalarArray(name);
    if (v.size() != expected)
        cfFatal(std::string(label) + " checkpoint: array '" + name + "' has "
                + std::to_string(v.size()) + " entries, expected "
                + std::to_string(expected));
    return v;
}

inline std::vector<Vector> cpVectorArray(const Checkpoint& cp, const std::string& name,
                                         std::size_t expected, const char* label)
{
    std::vector<Vector> v = cp.vectorArray(name);
    if (v.size() != expected)
        cfFatal(std::string(label) + " checkpoint: array '" + name + "' has "
                + std::to_string(v.size()) + " entries, expected "
                + std::to_string(expected));
    return v;
}

} // namespace app
} // namespace cf
