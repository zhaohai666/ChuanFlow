/* The pressure-dependent demo device: a resistance whose along-flow drop GROWS
 * with the downstream back-pressure the kernel hands it,
 *
 *     dpDrop = a + kP * pOutPa        (Pa, along the flow direction)
 *
 * so d(dpDrop)/d(pOut) = kP is nonzero. A q-only machine (the demo pump) has an
 * inlet-state-only curve, and freezing it across the conductance probe costs
 * nothing; a back-pressure-sensitive element (a breakout / choke / valve whose
 * Δp scales with the downstream pressure) does depend on the row's low-end
 * pressure, and a Jacobian that treats its offset as constant walks a slope the
 * device does not actually have. This library exists to make that difference
 * measurable in the steady Newton's iteration count. Speaks the same five-symbol
 * device ABI (cf/1d/UserDevice.h); dp is a DROP (resistance), never a lift.
 */
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cf/1d/UserDevice.h"

typedef struct
{
    double a;    /* Pa, the back-pressure-independent floor */
    double kP;   /* -, the slope d(dpDrop)/d(pOut) */
    double pRef; /* Pa, the back-pressure the drop is centred on */
    double qmax; /* m3/s */
    char err[256];
} DemoChokeP;

uint32_t cf_device_abi_version(void) { return CF_DEVICE_ABI_VERSION; }

static int pick(const char* s, const char* key, double* out)
{
    const size_t n = strlen(key);
    const char* p = s;
    while ((p = strstr(p, key)) != NULL)
    {
        const int ws = (p == s) || (!(isalnum((unsigned char)p[-1]) || p[-1] == '_'));
        const int we = !(isalnum((unsigned char)p[n]) || p[n] == '_');
        if (ws && we)
        {
            const char* q = p + n;
            while (*q == '"' || *q == ':' || *q == ' ' || *q == '=') ++q;
            char* end = NULL;
            const double v = strtod(q, &end);
            if (end != q) { *out = v; return 1; }
        }
        p += n;
    }
    return 0;
}

void* cf_device_create(const char* init)
{
    if (!init || !init[0]) return NULL;
    DemoChokeP* d = (DemoChokeP*)calloc(1, sizeof(DemoChokeP));
    if (!d) return NULL;
    d->qmax = 1e30;
    d->pRef = 0.0;
    if (!pick(init, "a", &d->a) || !pick(init, "kP", &d->kP))
    {
        free(d);
        return NULL;
    }
    pick(init, "qmax", &d->qmax);
    pick(init, "pRef", &d->pRef);
    if (!(d->a >= 0.0) || !(d->kP >= 0.0) || !(d->kP < 1.0) || !(d->qmax > 0.0))
    {
        free(d);
        return NULL;
    }
    return d;
}

void cf_device_destroy(void* device) { free(device); }

int cf_device_evaluate(void* device, const CfDeviceState* in, CfDeviceOut* out)
{
    DemoChokeP* d = (DemoChokeP*)device;
    double q = fabs(in->qTotal);
    out->dpRise = 0.0;
    out->dpDrop = 0.0;
    out->shaftPower = 0.0;
    out->temperatureRise = 0.0;
    out->rejected = 0;
    if (q > d->qmax)
    {
        snprintf(d->err, sizeof d->err,
                 "demo choke rejects q %.9g m3/s (qmax %.9g)", q, d->qmax);
        out->rejected = 1;
        return 0;
    }
    /* the drop grows with the downstream (outlet-face) pressure, centred on
     * pRef so the operating-point value stays small while the slope is kP */
    out->dpDrop = d->a + d->kP * (in->pOutPa - d->pRef);
    if (out->dpDrop < 0.0) out->dpDrop = 0.0;
    return 0;
}

const char* cf_device_last_error(void* device) { return ((DemoChokeP*)device)->err; }
