#define UNICODE
#define _UNICODE
#define COBJMACROS
#define _WIN32_WINNT 0x0601
#include <windows.h>
#include <shobjidl.h>
#include <wchar.h>

static volatile HWND g_owner_hwnd = NULL;

static void force_hwnd_foreground(HWND hwnd) {
    if (!hwnd) return;
    HWND fg = GetForegroundWindow();
    DWORD fg_tid = fg ? GetWindowThreadProcessId(fg, NULL) : 0;
    DWORD cur_tid = GetCurrentThreadId();
    BOOL attached = FALSE;
    AllowSetForegroundWindow(ASFW_ANY);
    if (fg_tid && cur_tid && fg_tid != cur_tid) {
        attached = AttachThreadInput(fg_tid, cur_tid, TRUE);
    }
    SetWindowPos(hwnd, HWND_TOPMOST, 360, 220, 1, 1, SWP_SHOWWINDOW);
    SetForegroundWindow(hwnd);
    BringWindowToTop(hwnd);
    SetFocus(hwnd);
    if (attached) {
        AttachThreadInput(fg_tid, cur_tid, FALSE);
    }
}

__declspec(dllexport) void centatom_close_active_dialog(void) {
    HWND owner = g_owner_hwnd;
    if (owner && IsWindow(owner)) {
        HWND popup = GetLastActivePopup(owner);
        if (popup && popup != owner && IsWindow(popup)) {
            PostMessageW(popup, WM_CLOSE, 0, 0);
        }
        PostMessageW(owner, WM_CLOSE, 0, 0);
    }
}

static int append_wstr(wchar_t *out_buf, int out_cap, int *pos, const wchar_t *str) {
    if (!str) return 0;
    int len = (int)wcslen(str);
    if (*pos > 0) {
        if (*pos + 1 >= out_cap) return 0;
        out_buf[(*pos)++] = L'\n';
    }
    if (*pos + len >= out_cap) return 0;
    wmemcpy(out_buf + *pos, str, (size_t)len);
    *pos += len;
    out_buf[*pos] = L'\0';
    return 1;
}

/*
 * mode 0: single_file
 * mode 1: multi_files
 * mode 2: import_folder
 * mode 3: output_folder
 * Returns 1 on selection, 0 on cancel, -1 on COM failure.
 */
__declspec(dllexport) int centatom_open_dialog(
    int mode,
    const wchar_t *initial_dir,
    wchar_t *out_buf,
    int out_cap
) {
    if (!out_buf || out_cap <= 4) return -1;
    out_buf[0] = L'\0';

    HRESULT hr = CoInitializeEx(NULL, COINIT_APARTMENTTHREADED | COINIT_DISABLE_OLE1DDE);
    BOOL need_uninit = SUCCEEDED(hr);

    IFileOpenDialog *pfd = NULL;
    hr = CoCreateInstance(
        &CLSID_FileOpenDialog,
        NULL,
        CLSCTX_INPROC_SERVER,
        &IID_IFileOpenDialog,
        (void **)&pfd
    );
    if (FAILED(hr) || !pfd) {
        if (need_uninit) CoUninitialize();
        return -1;
    }

    DWORD opts = 0;
    IFileOpenDialog_GetOptions(pfd, &opts);
    opts |= FOS_FORCEFILESYSTEM | FOS_NOCHANGEDIR | FOS_PATHMUSTEXIST;
    if (mode == 1) {
        opts |= FOS_ALLOWMULTISELECT | FOS_FILEMUSTEXIST;
        IFileOpenDialog_SetTitle(pfd, L"Select Multiple Genome FASTA Files (Ctrl/Shift)");
    } else if (mode == 2) {
        opts |= FOS_PICKFOLDERS;
        IFileOpenDialog_SetTitle(pfd, L"Select Folder Containing Genome FASTA Files");
    } else if (mode == 3) {
        opts |= FOS_PICKFOLDERS;
        IFileOpenDialog_SetTitle(pfd, L"Choose CentAtom Output Folder");
    } else {
        opts |= FOS_FILEMUSTEXIST;
        IFileOpenDialog_SetTitle(pfd, L"Select Genome FASTA File (.fa / .fna / .fa.gz)");
    }
    IFileOpenDialog_SetOptions(pfd, opts);

    if (mode == 0 || mode == 1) {
        COMDLG_FILTERSPEC filters[2];
        filters[0].pszName = L"FASTA Assemblies (*.fa;*.fasta;*.fna;*.fas;*.gz)";
        filters[0].pszSpec = L"*.fa;*.fasta;*.fna;*.fas;*.fa.gz;*.fasta.gz;*.fna.gz;*.fas.gz;*.gz";
        filters[1].pszName = L"All Files (*.*)";
        filters[1].pszSpec = L"*.*";
        IFileOpenDialog_SetFileTypes(pfd, 2, filters);
        IFileOpenDialog_SetFileTypeIndex(pfd, 1);
    }

    if (initial_dir && initial_dir[0]) {
        IShellItem *psiFolder = NULL;
        typedef HRESULT (WINAPI *PFN_SHCreateItemFromParsingName)(PCWSTR, IBindCtx *, REFIID, void **);
        HMODULE hShell32 = LoadLibraryW(L"shell32.dll");
        if (hShell32) {
            PFN_SHCreateItemFromParsingName pfnCreate =
                (PFN_SHCreateItemFromParsingName)GetProcAddress(hShell32, "SHCreateItemFromParsingName");
            if (pfnCreate && SUCCEEDED(pfnCreate(initial_dir, NULL, &IID_IShellItem, (void **)&psiFolder)) && psiFolder) {
                IFileOpenDialog_SetFolder(pfd, psiFolder);
                IShellItem_Release(psiFolder);
            }
            FreeLibrary(hShell32);
        }
    }

    HWND owner = CreateWindowExW(
        WS_EX_TOPMOST | WS_EX_TOOLWINDOW,
        L"STATIC",
        L"",
        WS_POPUP,
        360, 220, 1, 1,
        NULL, NULL, GetModuleHandleW(NULL), NULL
    );
    g_owner_hwnd = owner;
    force_hwnd_foreground(owner);

    hr = IFileOpenDialog_Show(pfd, owner);

    g_owner_hwnd = NULL;
    if (owner && IsWindow(owner)) {
        DestroyWindow(owner);
    }

    int ret = 0;
    if (SUCCEEDED(hr)) {
        int pos = 0;
        if (mode == 1) {
            IShellItemArray *pArr = NULL;
            if (SUCCEEDED(IFileOpenDialog_GetResults(pfd, &pArr)) && pArr) {
                DWORD count = 0;
                IShellItemArray_GetCount(pArr, &count);
                for (DWORD i = 0; i < count; i++) {
                    IShellItem *psi = NULL;
                    if (SUCCEEDED(IShellItemArray_GetItemAt(pArr, i, &psi)) && psi) {
                        PWSTR pszPath = NULL;
                        if (SUCCEEDED(IShellItem_GetDisplayName(psi, SIGDN_FILESYSPATH, &pszPath)) && pszPath) {
                            append_wstr(out_buf, out_cap, &pos, pszPath);
                            CoTaskMemFree(pszPath);
                        }
                        IShellItem_Release(psi);
                    }
                }
                IShellItemArray_Release(pArr);
                if (pos > 0) ret = 1;
            }
        } else {
            IShellItem *psi = NULL;
            if (SUCCEEDED(IFileOpenDialog_GetResult(pfd, &psi)) && psi) {
                PWSTR pszPath = NULL;
                if (SUCCEEDED(IShellItem_GetDisplayName(psi, SIGDN_FILESYSPATH, &pszPath)) && pszPath) {
                    if (append_wstr(out_buf, out_cap, &pos, pszPath)) ret = 1;
                    CoTaskMemFree(pszPath);
                }
                IShellItem_Release(psi);
            }
        }
    }

    IFileOpenDialog_Release(pfd);
    if (need_uninit) CoUninitialize();
    return ret;
}
