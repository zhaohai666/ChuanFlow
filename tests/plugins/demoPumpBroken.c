/* A user device library with an incomplete ABI: it exports the version,
 * the create/destroy pair and the error voice, but no cf_device_evaluate.
 * The kernel must refuse it at parse time ("does not export the full user
 * device ABI"), never fall back to a silent zero on the row. */
#include <stdint.h>
#include <stdlib.h>

#include "cf/1d/UserDevice.h"

uint32_t cf_device_abi_version(void) { return CF_DEVICE_ABI_VERSION; }

void* cf_device_create(const char* init)
{
    (void)init;
    return calloc(1, 16);
}

void cf_device_destroy(void* device) { free(device); }

const char* cf_device_last_error(void* device)
{
    (void)device;
    return "";
}
