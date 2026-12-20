#include "cf/1d/UserDevice.h"

#include <mutex>
#include <unordered_map>

#include "cf/common/Error.h"
#include "PluginLoad.h"

namespace cf
{

/// The user device registry. One dlopen per declared path (so two pipes
/// naming the same library share the handle and the library's own static
/// state), one created instance per distinct (path, init) pair (so two
/// pipes naming the same library with different configurations price
/// different machines). The handle is deliberately never closed: a device
/// instance outlives the network that parsed it, and unloading a plug-in
/// that may still be mid-march is not a thing the steady solver can
/// guarantee against. The registry is mutex-guarded because the steady
/// solve is single-threaded today but the row laws are callable from
/// anywhere.
namespace
{

struct Entry
{
    void* handle = nullptr;
    std::unordered_map<std::string, CfDeviceInstance> instances;
};

std::mutex g_mutex;
std::unordered_map<std::string, Entry> g_registry;

typedef uint32_t (*CfDeviceAbiFn)();
typedef void* (*CfDeviceCreateFn)(const char*);

} // namespace

const CfDeviceInstance* cfUserDeviceLoad(const std::string& path,
                                         const std::string& init)
{
    std::lock_guard<std::mutex> lock(g_mutex);
    Entry& e = g_registry[path];
    const auto it = e.instances.find(init);
    if (it != e.instances.end()) return &it->second;

    if (!e.handle)
    {
        // RTLD_NOW / eager resolution: resolve the whole object at load, so a
        // library that cannot link fails HERE (a loud parse-time refusal)
        // rather than on first call.
        e.handle = plugin::openLibrary(path);
        if (!e.handle)
        {
            const char* why = plugin::lastError();
            cfFatal("network: device library '" + path
                    + "' cannot be loaded: "
                    + std::string(why ? why : "unknown dl error")
                    + ": a user device is a declared machine, and a library"
                      " that will not load is refused, not skipped");
        }
        plugin::clearError(); // clear any stale error before the symbol lookups
    }

    // The whole ABI must be present, with the right version. A missing
    // symbol or a foreign version is a refusal, never a guess.
    void* sym = plugin::loadSymbol(e.handle, "cf_device_abi_version");
    const char* err = plugin::lastError();
    if (err || !sym)
        cfFatal("network: device library '" + path + "' does not export"
                " cf_device_abi_version: the user device ABI is"
                " cf_device_abi_version / cf_device_create /"
                " cf_device_destroy / cf_device_evaluate /"
                " cf_device_last_error, "
                + std::string(err ? err : "symbol not found"));
    const uint32_t abi =
        reinterpret_cast<CfDeviceAbiFn>(sym)();
    if (abi != CF_DEVICE_ABI_VERSION)
        cfFatal("network: device library '" + path + "' reports ABI version "
                + std::to_string(abi) + ", this kernel speaks version "
                + std::to_string(CF_DEVICE_ABI_VERSION)
                + ": a device whose ABI the kernel has not seen is refused,"
                  " not guessed");

    CfDeviceInstance inst;
    inst.library = path;
    void* sDestroy = plugin::loadSymbol(e.handle, "cf_device_destroy");
    void* sEval = plugin::loadSymbol(e.handle, "cf_device_evaluate");
    void* sErr = plugin::loadSymbol(e.handle, "cf_device_last_error");
    void* sCreate = plugin::loadSymbol(e.handle, "cf_device_create");
    err = plugin::lastError();
    if (err || !sDestroy || !sEval || !sErr || !sCreate)
        cfFatal("network: device library '" + path + "' does not export"
                " the full user device ABI: "
                + std::string(err ? err : "symbol not found"));
    inst.destroy =
        reinterpret_cast<void (*)(void*)>(sDestroy);
    inst.evaluate =
        reinterpret_cast<int (*)(void*, const CfDeviceState*, CfDeviceOut*)>(
            sEval);
    inst.lastError =
        reinterpret_cast<const char* (*)(void*)>(sErr);

    // Create the instance now, at parse time: a machine that cannot be
    // built from its declared configuration is a broken declaration, and
    // the solve never sees it.
    inst.device = reinterpret_cast<CfDeviceCreateFn>(sCreate)(init.c_str());
    if (!inst.device)
        cfFatal("network: device library '" + path + "' refused to create a"
                " device from init '" + init + "': a declared machine that"
                  " cannot be built is refused at parse time");

    const auto res = e.instances.emplace(init, inst);
    return &res.first->second;
}

CfDeviceOut cfUserDeviceEvaluate(const CfDeviceInstance* inst,
                                 const CfDeviceState& in)
{
    CfDeviceOut out{};
    if (!inst || !inst->evaluate)
        cfFatal("network: user device evaluated without a loaded instance");
    const int rc = inst->evaluate(inst->device, &in, &out);
    if (rc != 0 || out.rejected != 0)
    {
        const char* why = inst->lastError ? inst->lastError(inst->device)
                                          : nullptr;
        cfFatal("network: device library '" + inst->library
                + "' refused this duty point (q "
                + std::to_string(in.qTotal) + " m3/s, pIn "
                + std::to_string(in.pInPa) + " Pa): "
                + (why && why[0] ? why : "the plug-in said no and gave no"
                                         " message"));
    }
    if (!(out.dpRise >= 0.0) || !(out.dpDrop >= 0.0))
        cfFatal("network: device library '" + inst->library
                + "' returned a negative pressure number: dpRise and dpDrop"
                  " are magnitudes along the flow direction (rise "
                + std::to_string(out.dpRise) + ", drop "
                + std::to_string(out.dpDrop) + ")");
    return out;
}

} // namespace cf
