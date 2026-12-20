#include "cf/1d/UserCorrelation.h"

#include <mutex>
#include <unordered_map>

#include "cf/common/Error.h"
#include "PluginLoad.h"

namespace cf
{

/// 5.270 (batch I3): the registry. One dlopen per declared path, so two pipes
/// naming the same library share the handle (and the library's own static
/// state). The handle is deliberately never closed: a correlation function
/// pointer outlives the network that parsed it, and unloading a plug-in that
/// may still be mid-march is not a thing the steady solver can guarantee
/// against. The registry is mutex-guarded because the steady solve is
/// single-threaded today but the march surface is callable from anywhere.
namespace
{

struct Entry
{
    CfUserHoldupFn fn = nullptr;
};

std::mutex g_mutex;
std::unordered_map<std::string, Entry> g_registry;

} // namespace

CfUserHoldupFn cfUserCorrelationLoad(const std::string& path)
{
    std::lock_guard<std::mutex> lock(g_mutex);
    const auto it = g_registry.find(path);
    if (it != g_registry.end()) return it->second.fn;

    // RTLD_NOW / eager resolution: resolve the whole object at load, so a
    // library that cannot link fails HERE (a loud parse-time refusal) rather
    // than on first call.
    void* handle = plugin::openLibrary(path);
    if (!handle)
    {
        const char* why = plugin::lastError();
        cfFatal("network: correlationLibrary '" + path + "' cannot be loaded: "
                + std::string(why ? why : "unknown dl error")
                + ": a user correlation is a declared law, and a library that"
                  " will not load is refused, not skipped");
    }
    plugin::clearError(); // clear any stale error before the symbol lookup
    void* sym = plugin::loadSymbol(handle, "cfUserHoldup");
    const char* err = plugin::lastError();
    if (err || !sym)
    {
        // The handle stays registered (as a null entry) so a repeated
        // declaration reports the same message, and the library stays loaded
        // - unloading here could race with nothing, but refusing to close is
        // the simpler invariant and matches the cache above.
        g_registry[path] = Entry{nullptr};
        cfFatal("network: correlationLibrary '" + path + "' does not export"
                " cfUserHoldup: the user correlation ABI is"
                " double cfUserHoldup(const CfUserCorrelationIn*),"
                + std::string(err ? err : "symbol not found"));
    }
    Entry e;
    e.fn = reinterpret_cast<CfUserHoldupFn>(sym);
    g_registry[path] = e;
    return e.fn;
}

} // namespace cf
