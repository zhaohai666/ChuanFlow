/* The demo user device: a pure-C shared object that speaks the five-symbol
 * device ABI (cf/1d/UserDevice.h) with no ChuanFlow headers beyond that one.
 * It prices a quadratic lift curve
 *
 *     dp = a - b * q^2        (Pa, along the flow direction)
 *
 * on the in-situ total volume rate the kernel hands it, and refuses any
 * duty point above qmax: past that rate the machine gas-locks and says so,
 * and the kernel dies with this library's own message rather than inventing
 * an operating point the machine rejected.
 */
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cf/1d/UserDevice.h"

typedef struct
{
    double a;    /* shutoff lift, Pa */
    double b;    /* curvature, Pa / (m3/s)^2 */
    double qmax; /* m3/s, past this the machine refuses */
    char err[256];
} DemoPump;

uint32_t cf_device_abi_version(void)
{
    return CF_DEVICE_ABI_VERSION;
}

/* Read one number out of the init string, which arrives either as the
 * case's JSON ({"a":1.0e5,"b":5.0e9,"qmax":0.01}) or as plain key/value
 * text (a 1.0e5 b 5.0e9 qmax 0.01). The scan is deliberately dumb: find
 * the key as a whole word, skip ':' and spaces, strtod the number. */
static int pick(const char* s, const char* key, double* out)
{
    const size_t n = strlen(key);
    const char* p = s;
    while ((p = strstr(p, key)) != NULL)
    {
        const int wordStart = (p == s) || (!(isalnum((unsigned char)p[-1])
                                            || p[-1] == '_'));
        const int wordEnd = !(isalnum((unsigned char)p[n]) || p[n] == '_');
        if (wordStart && wordEnd)
        {
            const char* q = p + n;
            while (*q == '"' || *q == ':' || *q == ' ' || *q == '=') ++q;
            char* end = NULL;
            const double v = strtod(q, &end);
            if (end != q)
            {
                *out = v;
                return 1;
            }
        }
        p += n;
    }
    return 0;
}

void* cf_device_create(const char* init)
{
    if (!init || !init[0]) return NULL;
    DemoPump* d = (DemoPump*)calloc(1, sizeof(DemoPump));
    if (!d) return NULL;
    d->qmax = 1e30;
    if (!pick(init, "a", &d->a) || !pick(init, "b", &d->b))
    {
        free(d);
        return NULL; /* the kernel refuses a machine it cannot configure */
    }
    pick(init, "qmax", &d->qmax);
    if (!(d->a >= 0.0) || !(d->b >= 0.0) || !(d->qmax > 0.0))
    {
        free(d);
        return NULL;
    }
    return d;
}

void cf_device_destroy(void* device)
{
    free(device);
}

int cf_device_evaluate(void* device, const CfDeviceState* in,
                       CfDeviceOut* out)
{
    DemoPump* d = (DemoPump*)device;
    double q = fabs(in->qTotal);
    out->dpRise = 0.0;
    out->dpDrop = 0.0;
    out->shaftPower = 0.0;
    out->temperatureRise = 0.0;
    out->rejected = 0;
    if (q > d->qmax)
    {
        snprintf(d->err, sizeof d->err,
                 "demo pump gas-locks at q %.9g m3/s (qmax %.9g): the "
                 "machine refuses this duty point",
                 q, d->qmax);
        out->rejected = 1;
        return 0;
    }
    double dp = d->a - d->b * q * q;
    if (dp < 0.0) dp = 0.0;
    out->dpRise = dp;
    out->shaftPower = dp * q; /* work done ON the fluid, W */
    return 0;
}

const char* cf_device_last_error(void* device)
{
    return ((DemoPump*)device)->err;
}
