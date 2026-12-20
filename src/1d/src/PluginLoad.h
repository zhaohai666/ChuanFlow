#pragma once

// 5.543 (P0-1): minimal dynamic-library shim so the 1D kernel builds on
// Windows as well as POSIX. The POSIX path is the original dlopen/dlsym code
// verbatim; the Windows path maps the same three operations onto the Win32
// loader API (LoadLibrary/GetProcAddress/GetLastError). Nothing here changes
// the plug-in ABI or its refusal semantics on either platform.

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>

#include <cstdio>
#include <string>

namespace cf
{
namespace plugin
{

inline void* openLibrary(const std::string& path)
{
    return static_cast<void*>(LoadLibraryA(path.c_str()));
}

inline void* loadSymbol(void* handle, const char* name)
{
    return static_cast<void*>(
        GetProcAddress(static_cast<HMODULE>(handle), name));
}

inline const char* lastError()
{
    static thread_local char buf[256];
    const DWORD code = GetLastError();
    if (code == 0) return "unknown dl error";
    DWORD n = FormatMessageA(
        FORMAT_MESSAGE_FROM_SYSTEM | FORMAT_MESSAGE_IGNORE_INSERTS, nullptr,
        code, 0, buf, static_cast<DWORD>(sizeof(buf) - 1), nullptr);
    if (n == 0)
    {
        std::snprintf(buf, sizeof(buf), "Win32 error %lu",
                      static_cast<unsigned long>(code));
    }
    else
    {
        while (n > 0 && (buf[n - 1] == '\n' || buf[n - 1] == '\r'))
            buf[--n] = '\0';
    }
    return buf;
}

inline void clearError()
{
    SetLastError(0);
}

} // namespace plugin
} // namespace cf

#else

#include <dlfcn.h>

#include <string>

namespace cf
{
namespace plugin
{

inline void* openLibrary(const std::string& path)
{
    return dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
}

inline void* loadSymbol(void* handle, const char* name)
{
    return dlsym(handle, name);
}

inline const char* lastError()
{
    return dlerror();
}

inline void clearError()
{
    dlerror();
}

} // namespace plugin
} // namespace cf

#endif
