/* A user device library that speaks a foreign ABI: it exports the whole
 * five-symbol surface but reports version 2, so the kernel must refuse it
 * at load ("a device whose ABI the kernel has not seen is refused, not
 * guessed") rather than price a row on structs it has not agreed. */
#include <stdint.h>

uint32_t cf_device_abi_version(void) { return 2u; }

void* cf_device_create(const char* init) { (void)init; return (void*)1; }
void cf_device_destroy(void* device) { (void)device; }
int cf_device_evaluate(void* device, const void* in, void* out)
{
    (void)device; (void)in; (void)out;
    return 0;
}
const char* cf_device_last_error(void* device)
{
    (void)device;
    return "";
}
