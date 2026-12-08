#pragma once

/*
 * The USER device plug-in surface: a steady-network pipe may carry one
 * user-declared series machine, named by a `device{}` block and priced by a
 * shared object the kernel dlopen()s at parse time.
 *
 * The contract is a plain C ABI on purpose: a user writes C (or extern "C"
 * C++), no ChuanFlow headers beyond this one, no name mangling, no STL.
 * The five symbols below are the whole interface.
 *
 * ABI CONTRACT
 *   Version.  cf_device_abi_version() must return CF_DEVICE_ABI_VERSION.
 *             Any other value is a fatal refusal at load: the kernel will
 *             not guess what a struct it has not seen means. New fields may
 *             only be APPENDED to CfDeviceState / CfDeviceOut, and the
 *             version bumped; a plug-in built against v1 keeps working on
 *             every field it declares.
 *   Units.    Everything crossing the boundary is SI: Pa absolute, K,
 *             kg/s, m3/s (in-situ, at the inlet state), kg/m3. dp is Pa.
 *   Ownership. cf_device_create() owns its configuration string for the
 *             call only (the kernel frees it immediately after); the device
 *             instance it returns is owned by the plug-in and lives until
 *             cf_device_destroy(). The CfDeviceState handed to evaluate is
 *             owned by the kernel and valid for the call only.
 *   Threading. The steady solve is single threaded: evaluate() is called
 *             from one thread at a time, in solve order, but the kernel
 *             gives no re-entrancy guarantee across a row's internal
 *             rate iteration - a device that caches its last answer must
 *             key on the state it was given, not assume one call per step.
 *   Rejection. A non-zero `rejected` in CfDeviceOut (or a non-zero return
 *             from cf_device_evaluate()) says the device cannot hold this
 *             duty point. The kernel then stops the solve loudly: it reads
 *             cf_device_last_error() and dies with that message. A silent
 *             zero is never an answer the kernel invents for a machine
 *             that refused to run.
 */

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* The one ABI version this kernel loads. */
#define CF_DEVICE_ABI_VERSION 1u

/* The state the kernel hands the device at its inlet, SI, POD, fixed
 * layout (append-only). */
typedef struct CfDeviceState
{
    double massRate;   /* kg/s, signed: + flows from the pipe's `from` node
                        * toward its `to` node */
    double pInPa;      /* Pa abs, the pressure at the device's inlet face */
    double pOutPa;     /* Pa abs, the pressure at the device's outlet face
                        * (the network's current estimate of the far node) */
    double temperature;/* K, the stream temperature at the inlet */
    double qGas;       /* m3/s, free gas at in-situ inlet conditions */
    double qOil;       /* m3/s, oil (or the single stream on a pvt-table
                        * network) at in-situ inlet conditions */
    double qWater;     /* m3/s, water at in-situ inlet conditions */
    double qTotal;     /* m3/s, qGas + qOil + qWater */
    double rhoMix;     /* kg/m3, no-slip mixture density at the inlet */
    double rhoGas;     /* kg/m3, in-situ gas density (0 with no gas) */
    double rhoOil;     /* kg/m3, in-situ oil density */
    double rhoWater;   /* kg/m3, in-situ water density */
    int phaseFlags;    /* bit0: free gas, bit1: oil, bit2: water */
    int direction;     /* +1 from->to, -1 to->from: which face is the inlet */
} CfDeviceState;

/* What the device says about this duty point, SI, POD, fixed layout
 * (append-only). Both pressure numbers are booked ALONG THE FLOW
 * DIRECTION (the inlet the kernel priced is the one `direction` names):
 * a pump lifting the stream fills dpRise, a valve eating it fills
 * dpDrop; the net series resistance the row carries is
 * dpDrop - dpRise. */
typedef struct CfDeviceOut
{
    double dpRise;         /* Pa, >= 0: pressure the device ADDS */
    double dpDrop;         /* Pa, >= 0: pressure the device CONSUMES */
    double shaftPower;     /* W, signed: > 0 when the device does work on
                            * the fluid (a pump), < 0 when it extracts */
    double temperatureRise;/* K, optional outlet correction; 0 = none */
    int rejected;          /* non-zero: the device refuses this duty point;
                            * the kernel dies with cf_device_last_error() */
} CfDeviceOut;

/* ---- the five exported symbols ---- */

/* Must return CF_DEVICE_ABI_VERSION. */
uint32_t cf_device_abi_version(void);

/* Instantiate one device from the case's `init` string (JSON or plain
 * key/value text, as written in the case; the kernel passes it through
 * untouched). NULL is a fatal refusal at parse time. */
void* cf_device_create(const char* init);

/* Tear down one instance created by cf_device_create. */
void cf_device_destroy(void* device);

/* Price one duty point. Return 0 on success; any non-zero return is the
 * same refusal as out->rejected != 0. */
int cf_device_evaluate(void* device, const CfDeviceState* in,
                       CfDeviceOut* out);

/* The refusal message for the last rejected call: a NUL-terminated C
 * string owned by the plug-in, valid until the next evaluate on the same
 * instance. */
const char* cf_device_last_error(void* device);

#ifdef __cplusplus
}
#endif

#ifdef __cplusplus
#include <string>

namespace cf
{

/// One loaded, created, ready-to-price user device: the resolved entry
/// points of one library plus the instance built from one `init` string.
/// Opaque to plug-ins; the kernel owns its lifetime through the registry.
struct CfDeviceInstance
{
    void (*destroy)(void*) = nullptr;
    int (*evaluate)(void*, const CfDeviceState*, CfDeviceOut*) = nullptr;
    const char* (*lastError)(void*) = nullptr;
    void* device = nullptr;      // the plug-in's instance
    std::string library;         // the declared path, for the error voice
};

/// Load (dlopen, cached per path) a user device library, check its ABI
/// version, and create one instance for `init`. Every failure - a library
/// that will not open, a missing symbol, a version that is not 1, a create
/// that returns null - is a fatal error at PARSE time, never a silent
/// fallback. The handle is deliberately never closed (the same invariant
/// as the user correlation registry: a device pointer outlives the network
/// that parsed it).
const CfDeviceInstance* cfUserDeviceLoad(const std::string& path,
                                         const std::string& init);

/// Price one duty point. A non-zero evaluate return or a non-zero
/// `rejected` is fatal: the kernel dies with the plug-in's own
/// cf_device_last_error() message.
CfDeviceOut cfUserDeviceEvaluate(const CfDeviceInstance* inst,
                                 const CfDeviceState& in);

} // namespace cf
#endif // __cplusplus
