#define UNICODE
#define _UNICODE
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <stdio.h>
#include <wchar.h>

int wmain(int argc, wchar_t **argv) {
    (void)argc;
    (void)argv;

    wchar_t base_dir[MAX_PATH * 2];
    GetModuleFileNameW(NULL, base_dir, MAX_PATH * 2 - 1);
    wchar_t *slash = wcsrchr(base_dir, L'\\');
    if (slash) *slash = L'\0';

    wchar_t engine_path[MAX_PATH * 2];
    _snwprintf(engine_path, MAX_PATH * 2 - 1, L"%s\\bin\\centatom-engine.exe", base_dir);

    if (GetFileAttributesW(engine_path) == INVALID_FILE_ATTRIBUTES) {
        fwprintf(stderr, L"Error: missing '%s'. Please extract the full CentAtom portable archive.\n", engine_path);
        return 1;
    }

    const wchar_t *full_cmd = GetCommandLineW();
    const wchar_t *p = full_cmd;
    if (*p == L'"') {
        p++;
        while (*p && *p != L'"') p++;
        if (*p == L'"') p++;
    } else {
        while (*p && *p != L' ' && *p != L'\t') p++;
    }
    while (*p == L' ' || *p == L'\t') p++;

    size_t cap = wcslen(engine_path) + wcslen(p) + 32;
    wchar_t *new_cmd = (wchar_t *)HeapAlloc(GetProcessHeap(), HEAP_ZERO_MEMORY, cap * sizeof(wchar_t));
    if (!new_cmd) return 1;
    if (*p) {
        _snwprintf(new_cmd, cap - 1, L"\"%s\" %s", engine_path, p);
    } else {
        _snwprintf(new_cmd, cap - 1, L"\"%s\" --help", engine_path);
    }

    STARTUPINFOW si;
    PROCESS_INFORMATION pi;
    ZeroMemory(&si, sizeof(si));
    ZeroMemory(&pi, sizeof(pi));
    si.cb = sizeof(si);

    BOOL ok = CreateProcessW(
        engine_path,
        new_cmd,
        NULL,
        NULL,
        TRUE,
        0,
        NULL,
        NULL,
        &si,
        &pi
    );
    HeapFree(GetProcessHeap(), 0, new_cmd);
    if (!ok) {
        fwprintf(stderr, L"Error: failed to launch centatom-engine.exe (code %lu).\n", GetLastError());
        return 1;
    }

    CloseHandle(pi.hThread);
    WaitForSingleObject(pi.hProcess, INFINITE);
    DWORD exit_code = 0;
    GetExitCodeProcess(pi.hProcess, &exit_code);
    CloseHandle(pi.hProcess);
    return (int)exit_code;
}
