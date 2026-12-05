#define UNICODE
#define _UNICODE
#define WIN32_LEAN_AND_MEAN
#define _WIN32_WINNT 0x0601
#include <winsock2.h>
#include <ws2tcpip.h>
#include <windows.h>
#include <shellapi.h>
#include <stdio.h>
#include <wchar.h>
#include <math.h>

#define TIMER_ID_ANIM 101
#define WM_ENGINE_READY (WM_APP + 1)
#define WM_ENGINE_FAILED (WM_APP + 2)

static volatile LONG g_ready = 0;
static volatile LONG g_failed = 0;
static volatile LONG g_cancelled = 0;
static HANDLE g_engine_proc = NULL;
static int g_port = 0;
static double g_progress = 2.0;
static DWORD g_start_tick = 0;
static int g_ready_hold_ticks = 0;
static BOOL g_close_hover = FALSE;
static int g_dpi = 96;
static wchar_t g_engine_path[MAX_PATH * 2];
static wchar_t g_base_dir[MAX_PATH * 2];

static int S(int px) {
    return MulDiv(px, g_dpi, 96);
}

static int pick_free_port(void) {
    SOCKET s = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
    if (s == INVALID_SOCKET) return 18940;
    struct sockaddr_in addr;
    ZeroMemory(&addr, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;
    int port = 18940;
    if (bind(s, (struct sockaddr *)&addr, sizeof(addr)) == 0) {
        int len = sizeof(addr);
        if (getsockname(s, (struct sockaddr *)&addr, &len) == 0) {
            port = ntohs(addr.sin_port);
        }
    }
    closesocket(s);
    return port;
}

static BOOL probe_http_ready(int port) {
    SOCKET s = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
    if (s == INVALID_SOCKET) return FALSE;

    DWORD timeout_ms = 250;
    setsockopt(s, SOL_SOCKET, SO_RCVTIMEO, (const char *)&timeout_ms, sizeof(timeout_ms));
    setsockopt(s, SOL_SOCKET, SO_SNDTIMEO, (const char *)&timeout_ms, sizeof(timeout_ms));

    struct sockaddr_in addr;
    ZeroMemory(&addr, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = htons((u_short)port);

    BOOL ok = FALSE;
    if (connect(s, (struct sockaddr *)&addr, sizeof(addr)) == 0) {
        const char *req = "GET /api/system HTTP/1.0\r\nHost: 127.0.0.1\r\nConnection: close\r\n\r\n";
        send(s, req, (int)strlen(req), 0);
        char buf[256];
        int n = recv(s, buf, sizeof(buf) - 1, 0);
        if (n > 12) {
            buf[n] = '\0';
            if (strstr(buf, "200") != NULL) {
                ok = TRUE;
            }
        }
    }
    closesocket(s);
    return ok;
}

static HANDLE open_temp_log_handle(void) {
    wchar_t tmp_dir[MAX_PATH + 16];
    wchar_t log_file[MAX_PATH * 2];
    DWORD n = GetTempPathW(MAX_PATH, tmp_dir);
    if (!n || n > MAX_PATH) return INVALID_HANDLE_VALUE;
    _snwprintf(log_file, MAX_PATH * 2 - 1, L"%sCentAtom_Engine.log", tmp_dir);

    SECURITY_ATTRIBUTES sa;
    ZeroMemory(&sa, sizeof(sa));
    sa.nLength = sizeof(sa);
    sa.bInheritHandle = TRUE;

    HANDLE h = CreateFileW(
        log_file,
        FILE_APPEND_DATA,
        FILE_SHARE_READ | FILE_SHARE_WRITE,
        &sa,
        OPEN_ALWAYS,
        FILE_ATTRIBUTE_NORMAL,
        NULL
    );
    return h;
}

static DWORD WINAPI monitor_thread_proc(LPVOID param) {
    HWND hwnd = (HWND)param;
    wchar_t cmdline[MAX_PATH * 2 + 128];
    _snwprintf(
        cmdline,
        sizeof(cmdline) / sizeof(wchar_t) - 1,
        L"\"%s\" gui --host 127.0.0.1 --port %d",
        g_engine_path,
        g_port
    );

    HANDLE hLog = open_temp_log_handle();
    STARTUPINFOW si;
    PROCESS_INFORMATION pi;
    ZeroMemory(&si, sizeof(si));
    ZeroMemory(&pi, sizeof(pi));
    si.cb = sizeof(si);
    si.dwFlags = STARTF_USESHOWWINDOW;
    si.wShowWindow = SW_HIDE;
    BOOL inherit = FALSE;
    if (hLog != INVALID_HANDLE_VALUE) {
        si.dwFlags |= STARTF_USESTDHANDLES;
        si.hStdOutput = hLog;
        si.hStdError = hLog;
        si.hStdInput = INVALID_HANDLE_VALUE;
        inherit = TRUE;
    }

    BOOL started = CreateProcessW(
        g_engine_path,
        cmdline,
        NULL,
        NULL,
        inherit,
        CREATE_NO_WINDOW,
        NULL,
        g_base_dir,
        &si,
        &pi
    );
    if (hLog != INVALID_HANDLE_VALUE) CloseHandle(hLog);
    if (!started) {
        InterlockedExchange(&g_failed, 1);
        PostMessageW(hwnd, WM_ENGINE_FAILED, 0, 0);
        return 1;
    }
    CloseHandle(pi.hThread);
    g_engine_proc = pi.hProcess;

    for (int iter = 0; iter < 600; iter++) {
        if (InterlockedCompareExchange(&g_cancelled, 0, 0)) {
            return 0;
        }
        if (probe_http_ready(g_port)) {
            InterlockedExchange(&g_ready, 1);
            PostMessageW(hwnd, WM_ENGINE_READY, 0, 0);
            return 0;
        }
        DWORD wait_rc = WaitForSingleObject(pi.hProcess, 75);
        if (wait_rc == WAIT_OBJECT_0) {
            if (probe_http_ready(g_port)) {
                InterlockedExchange(&g_ready, 1);
                PostMessageW(hwnd, WM_ENGINE_READY, 0, 0);
            } else {
                InterlockedExchange(&g_failed, 1);
                PostMessageW(hwnd, WM_ENGINE_FAILED, 0, 0);
            }
            return 0;
        }
    }

    InterlockedExchange(&g_failed, 1);
    PostMessageW(hwnd, WM_ENGINE_FAILED, 0, 0);
    return 0;
}

static void get_close_rect(RECT *rcClient, RECT *rcClose) {
    rcClose->right = rcClient->right - S(12);
    rcClose->left = rcClose->right - S(26);
    rcClose->top = S(12);
    rcClose->bottom = rcClose->top + S(26);
}

static void paint_splash(HWND hwnd, HDC hdc) {
    RECT rc;
    GetClientRect(hwnd, &rc);
    int w = rc.right - rc.left;
    int h = rc.bottom - rc.top;

    HDC memDC = CreateCompatibleDC(hdc);
    HBITMAP memBmp = CreateCompatibleBitmap(hdc, w, h);
    HBITMAP oldBmp = (HBITMAP)SelectObject(memDC, memBmp);

    /* Card background & crisp border */
    HBRUSH bgBrush = CreateSolidBrush(RGB(255, 255, 255));
    FillRect(memDC, &rc, bgBrush);
    DeleteObject(bgBrush);

    HPEN borderPen = CreatePen(PS_SOLID, S(1), RGB(203, 213, 225));
    HPEN oldPen = (HPEN)SelectObject(memDC, borderPen);
    HBRUSH nullBrush = (HBRUSH)GetStockObject(NULL_BRUSH);
    HBRUSH oldBrush = (HBRUSH)SelectObject(memDC, nullBrush);
    Rectangle(memDC, 0, 0, w, h);
    SelectObject(memDC, oldBrush);
    SelectObject(memDC, oldPen);
    DeleteObject(borderPen);

    /* Top royal-blue accent strip */
    RECT topBar = { S(1), S(1), w - S(1), S(5) };
    HBRUSH accentBrush = CreateSolidBrush(RGB(29, 78, 216));
    FillRect(memDC, &topBar, accentBrush);
    DeleteObject(accentBrush);

    SetBkMode(memDC, TRANSPARENT);

    /* 'CA' rounded brand badge */
    RECT badgeRc = { S(24), S(24), S(64), S(64) };
    HBRUSH badgeBrush = CreateSolidBrush(RGB(37, 99, 235));
    HPEN badgePen = CreatePen(PS_SOLID, 1, RGB(37, 99, 235));
    SelectObject(memDC, badgeBrush);
    SelectObject(memDC, badgePen);
    RoundRect(memDC, badgeRc.left, badgeRc.top, badgeRc.right, badgeRc.bottom, S(10), S(10));
    DeleteObject(badgeBrush);
    DeleteObject(badgePen);

    HFONT fBadge = CreateFontW(
        -S(16), 0, 0, 0, FW_BOLD, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
        OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY,
        DEFAULT_PITCH | FF_SWISS, L"Segoe UI"
    );
    HFONT oldFont = (HFONT)SelectObject(memDC, fBadge);
    SetTextColor(memDC, RGB(255, 255, 255));
    DrawTextW(memDC, L"CA", -1, &badgeRc, DT_CENTER | DT_VCENTER | DT_SINGLELINE);

    /* Close button (top-right) */
    RECT closeRc;
    get_close_rect(&rc, &closeRc);
    if (g_close_hover) {
        HBRUSH hbr = CreateSolidBrush(RGB(241, 245, 249));
        HPEN hpn = CreatePen(PS_SOLID, 1, RGB(241, 245, 249));
        SelectObject(memDC, hbr);
        SelectObject(memDC, hpn);
        RoundRect(memDC, closeRc.left, closeRc.top, closeRc.right, closeRc.bottom, S(6), S(6));
        DeleteObject(hbr);
        DeleteObject(hpn);
    }
    HFONT fClose = CreateFontW(
        -S(13), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
        OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY,
        DEFAULT_PITCH | FF_SWISS, L"Segoe UI"
    );
    SelectObject(memDC, fClose);
    SetTextColor(memDC, g_close_hover ? RGB(15, 23, 42) : RGB(148, 163, 184));
    DrawTextW(memDC, L"\x2715", -1, &closeRc, DT_CENTER | DT_VCENTER | DT_SINGLELINE);

    /* Title & Subtitle */
    HFONT fTitle = CreateFontW(
        -S(17), 0, 0, 0, FW_BOLD, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
        OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY,
        DEFAULT_PITCH | FF_SWISS, L"Segoe UI"
    );
    SelectObject(memDC, fTitle);
    SetTextColor(memDC, RGB(15, 23, 42));
    RECT titleRc = { S(76), S(23), w - S(48), S(46) };
    DrawTextW(memDC, L"CentAtom Desktop Studio  v1.0.0", -1, &titleRc, DT_LEFT | DT_VCENTER | DT_SINGLELINE);

    HFONT fSub = CreateFontW(
        -S(12), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
        OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY,
        DEFAULT_PITCH | FF_SWISS, L"Microsoft YaHei UI"
    );
    SelectObject(memDC, fSub);
    SetTextColor(memDC, RGB(100, 116, 139));
    RECT subRc = { S(76), S(45), w - S(24), S(66) };
    DrawTextW(memDC, L"Whole-Chromosome Centromere Localization & Pangenome Studio", -1, &subRc, DT_LEFT | DT_VCENTER | DT_SINGLELINE);

    /* Dynamic status text + Percentage */
    int pct = (int)(g_progress + 0.5);
    if (pct < 1) pct = 1;
    if (pct > 100) pct = 100;

    const wchar_t *statusTxt = L"\x6b63\x5728\x89e3\x538b\x5355\x6587\x4ef6\x8fd0\x884c\x7ec4\x4ef6...  Extracting portable runtime...";
    if (pct >= 100) {
        statusTxt = L"\x542f\x52a8\x5b8c\x6210\xff0c\x6b63\x5728\x6253\x5f00\x5de5\x4f5c\x53f0...  Ready! Launching Studio...";
    } else if (pct >= 74) {
        statusTxt = L"\x6b63\x5728\x542f\x52a8\x672c\x5730\x53ef\x89c6\x5316\x670d\x52a1...  Starting local Studio server...";
    } else if (pct >= 42) {
        statusTxt = L"\x6b63\x5728\x52a0\x8f7d C k-mer \x5f15\x64ce\x4e0e\x7ed8\x56fe\x6838\x5fc3...  Loading C k-mer & plot engine...";
    }

    HFONT fStat = CreateFontW(
        -S(12), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
        OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY,
        DEFAULT_PITCH | FF_SWISS, L"Microsoft YaHei UI"
    );
    SelectObject(memDC, fStat);
    SetTextColor(memDC, RGB(51, 65, 85));
    RECT statRc = { S(24), S(96), w - S(72), S(118) };
    DrawTextW(memDC, statusTxt, -1, &statRc, DT_LEFT | DT_VCENTER | DT_SINGLELINE);

    HFONT fPct = CreateFontW(
        -S(12), 0, 0, 0, FW_BOLD, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
        OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY,
        DEFAULT_PITCH | FF_SWISS, L"Segoe UI"
    );
    SelectObject(memDC, fPct);
    SetTextColor(memDC, RGB(37, 99, 235));
    wchar_t pctBuf[16];
    _snwprintf(pctBuf, 15, L"%d%%", pct);
    RECT pctRc = { w - S(72), S(96), w - S(24), S(118) };
    DrawTextW(memDC, pctBuf, -1, &pctRc, DT_RIGHT | DT_VCENTER | DT_SINGLELINE);

    /* Progress bar track & active bar */
    int barLeft = S(24), barRight = w - S(24);
    int barTop = S(124), barBot = S(136);
    int barW = barRight - barLeft;
    HBRUSH trackBrush = CreateSolidBrush(RGB(226, 232, 240));
    HPEN trackPen = CreatePen(PS_SOLID, 1, RGB(226, 232, 240));
    SelectObject(memDC, trackBrush);
    SelectObject(memDC, trackPen);
    RoundRect(memDC, barLeft, barTop, barRight, barBot, S(6), S(6));
    DeleteObject(trackBrush);
    DeleteObject(trackPen);

    int fillW = (int)(barW * (g_progress / 100.0));
    if (fillW < S(10)) fillW = S(10);
    if (fillW > barW) fillW = barW;
    HBRUSH fillBrush = CreateSolidBrush(pct >= 100 ? RGB(22, 163, 74) : RGB(37, 99, 235));
    HPEN fillPen = CreatePen(PS_SOLID, 1, pct >= 100 ? RGB(22, 163, 74) : RGB(37, 99, 235));
    SelectObject(memDC, fillBrush);
    SelectObject(memDC, fillPen);
    RoundRect(memDC, barLeft, barTop, barLeft + fillW, barBot, S(6), S(6));
    DeleteObject(fillBrush);
    DeleteObject(fillPen);

    /* Subtle footer hint */
    SetTextColor(memDC, RGB(148, 163, 184));
    SelectObject(memDC, fSub);
    RECT footRc = { S(24), S(150), w - S(24), S(172) };
    DrawTextW(
        memDC,
        L"Zero-install single-file bundle \x00b7 Bundled minimap2 + C k-mer engine",
        -1,
        &footRc,
        DT_LEFT | DT_VCENTER | DT_SINGLELINE
    );

    BitBlt(hdc, 0, 0, w, h, memDC, 0, 0, SRCCOPY);

    SelectObject(memDC, oldFont);
    DeleteObject(fBadge);
    DeleteObject(fClose);
    DeleteObject(fTitle);
    DeleteObject(fSub);
    DeleteObject(fStat);
    DeleteObject(fPct);
    SelectObject(memDC, oldBmp);
    DeleteObject(memBmp);
    DeleteDC(memDC);
}

static LRESULT CALLBACK SplashWndProc(HWND hwnd, UINT msg, WPARAM wParam, LPARAM lParam) {
    switch (msg) {
        case WM_ERASEBKGND:
            return 1;

        case WM_PAINT: {
            PAINTSTRUCT ps;
            HDC hdc = BeginPaint(hwnd, &ps);
            paint_splash(hwnd, hdc);
            EndPaint(hwnd, &ps);
            return 0;
        }

        case WM_MOUSEMOVE: {
            POINT pt = { (short)LOWORD(lParam), (short)HIWORD(lParam) };
            RECT rc, closeRc;
            GetClientRect(hwnd, &rc);
            get_close_rect(&rc, &closeRc);
            BOOL hover = PtInRect(&closeRc, pt);
            if (hover != g_close_hover) {
                g_close_hover = hover;
                InvalidateRect(hwnd, &closeRc, FALSE);
            }
            return 0;
        }

        case WM_LBUTTONUP: {
            POINT pt = { (short)LOWORD(lParam), (short)HIWORD(lParam) };
            RECT rc, closeRc;
            GetClientRect(hwnd, &rc);
            get_close_rect(&rc, &closeRc);
            if (PtInRect(&closeRc, pt)) {
                InterlockedExchange(&g_cancelled, 1);
                if (g_engine_proc) {
                    TerminateProcess(g_engine_proc, 0);
                }
                DestroyWindow(hwnd);
            }
            return 0;
        }

        case WM_NCHITTEST: {
            POINT pt = { (short)LOWORD(lParam), (short)HIWORD(lParam) };
            ScreenToClient(hwnd, &pt);
            RECT rc, closeRc;
            GetClientRect(hwnd, &rc);
            get_close_rect(&rc, &closeRc);
            if (PtInRect(&closeRc, pt)) return HTCLIENT;
            return HTCAPTION;
        }

        case WM_TIMER:
            if (wParam == TIMER_ID_ANIM) {
                if (InterlockedCompareExchange(&g_ready, 0, 0)) {
                    g_progress += (100.0 - g_progress) * 0.55;
                    if (g_progress > 99.4) {
                        g_progress = 100.0;
                        g_ready_hold_ticks++;
                        if (g_ready_hold_ticks >= 7) {
                            KillTimer(hwnd, TIMER_ID_ANIM);
                            DestroyWindow(hwnd);
                            return 0;
                        }
                    }
                } else {
                    double elapsed = (GetTickCount() - g_start_tick) / 1000.0;
                    /* Smooth asymptotic curve reaching ~45% at 1.0s, ~75% at 2.2s, ~94% max while waiting */
                    double target = 94.5 * (1.0 - exp(-elapsed / 1.45));
                    if (target > g_progress) {
                        g_progress = target;
                    }
                }
                InvalidateRect(hwnd, NULL, FALSE);
            }
            return 0;

        case WM_ENGINE_READY:
            g_progress = (g_progress < 92.0) ? 92.0 : g_progress;
            InvalidateRect(hwnd, NULL, FALSE);
            return 0;

        case WM_ENGINE_FAILED:
            KillTimer(hwnd, TIMER_ID_ANIM);
            DestroyWindow(hwnd);
            MessageBoxW(
                NULL,
                L"CentAtom runtime engine failed to start.\nPlease make sure 'bin\\centatom-engine.exe' was extracted alongside CentAtom.exe.",
                L"CentAtom Startup Error",
                MB_ICONERROR | MB_OK
            );
            return 0;

        case WM_DESTROY:
            PostQuitMessage(0);
            return 0;
    }
    return DefWindowProcW(hwnd, msg, wParam, lParam);
}

static int forward_direct_args(const wchar_t *engine_path, const wchar_t *base_dir) {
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
    _snwprintf(new_cmd, cap - 1, L"\"%s\" %s", engine_path, p);

    HANDLE hLog = open_temp_log_handle();
    STARTUPINFOW si;
    PROCESS_INFORMATION pi;
    ZeroMemory(&si, sizeof(si));
    ZeroMemory(&pi, sizeof(pi));
    si.cb = sizeof(si);
    si.dwFlags = STARTF_USESHOWWINDOW;
    si.wShowWindow = SW_HIDE;
    BOOL inherit = FALSE;
    if (hLog != INVALID_HANDLE_VALUE) {
        si.dwFlags |= STARTF_USESTDHANDLES;
        si.hStdOutput = hLog;
        si.hStdError = hLog;
        si.hStdInput = INVALID_HANDLE_VALUE;
        inherit = TRUE;
    }
    BOOL ok = CreateProcessW(
        engine_path, new_cmd, NULL, NULL, inherit, CREATE_NO_WINDOW, NULL, base_dir, &si, &pi
    );
    if (hLog != INVALID_HANDLE_VALUE) CloseHandle(hLog);
    HeapFree(GetProcessHeap(), 0, new_cmd);
    if (!ok) return 1;
    CloseHandle(pi.hThread);
    WaitForSingleObject(pi.hProcess, INFINITE);
    DWORD exit_code = 0;
    GetExitCodeProcess(pi.hProcess, &exit_code);
    CloseHandle(pi.hProcess);
    return (int)exit_code;
}

int WINAPI wWinMain(HINSTANCE hInst, HINSTANCE hPrev, PWSTR lpCmdLine, int nCmdShow) {
    (void)hPrev;
    (void)lpCmdLine;
    (void)nCmdShow;

    GetModuleFileNameW(NULL, g_base_dir, MAX_PATH * 2 - 1);
    wchar_t *slash = wcsrchr(g_base_dir, L'\\');
    if (slash) *slash = L'\0';
    _snwprintf(g_engine_path, MAX_PATH * 2 - 1, L"%s\\bin\\centatom-engine.exe", g_base_dir);

    int argc = 0;
    LPWSTR *argv = CommandLineToArgvW(GetCommandLineW(), &argc);
    if (argv) LocalFree(argv);
    if (argc > 1) {
        return forward_direct_args(g_engine_path, g_base_dir);
    }

    if (GetFileAttributesW(g_engine_path) == INVALID_FILE_ATTRIBUTES) {
        MessageBoxW(
            NULL,
            L"Could not find 'bin\\centatom-engine.exe'.\n\x8bf7\x5148\x5c06 ZIP \x538b\x7f29\x5305\x5b8c\x6574\x89e3\x538b\x540e\x518d\x53cc\x51fb\x8fd0\x884c CentAtom.exe\uff01\n(Please extract the entire ZIP folder before running CentAtom.exe.)",
            L"CentAtom Portable",
            MB_ICONWARNING | MB_OK
        );
        return 1;
    }

    /* Enable crisp high-DPI rendering on Windows 10/11 */
    HMODULE hUser32 = LoadLibraryW(L"user32.dll");
    if (hUser32) {
        typedef BOOL (WINAPI *PFN_SetProcessDPIAware)(void);
        PFN_SetProcessDPIAware pfnDpi = (PFN_SetProcessDPIAware)GetProcAddress(hUser32, "SetProcessDPIAware");
        if (pfnDpi) pfnDpi();
        FreeLibrary(hUser32);
    }
    HDC screenDC = GetDC(NULL);
    if (screenDC) {
        g_dpi = GetDeviceCaps(screenDC, LOGPIXELSX);
        if (g_dpi < 96) g_dpi = 96;
        ReleaseDC(NULL, screenDC);
    }

    WSADATA wsa;
    WSAStartup(MAKEWORD(2, 2), &wsa);
    g_port = pick_free_port();

    WNDCLASSEXW wc;
    ZeroMemory(&wc, sizeof(wc));
    wc.cbSize = sizeof(wc);
    wc.style = CS_HREDRAW | CS_VREDRAW | CS_DROPSHADOW;
    wc.lpfnWndProc = SplashWndProc;
    wc.hInstance = hInst;
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    wc.hIcon = LoadIcon(NULL, IDI_APPLICATION);
    wc.lpszClassName = L"CentAtomSplashWnd";
    RegisterClassExW(&wc);

    int winW = S(486), winH = S(188);
    int scrW = GetSystemMetrics(SM_CXSCREEN);
    int scrH = GetSystemMetrics(SM_CYSCREEN);
    int posX = (scrW - winW) / 2;
    int posY = (scrH - winH) / 2 - S(24);

    HWND hwnd = CreateWindowExW(
        WS_EX_TOPMOST | WS_EX_APPWINDOW,
        L"CentAtomSplashWnd",
        L"CentAtom Desktop Studio",
        WS_POPUP | WS_VISIBLE,
        posX, posY, winW, winH,
        NULL, NULL, hInst, NULL
    );

    /* Apply native Windows 11 rounded corners when available */
    HMODULE hDwm = LoadLibraryW(L"dwmapi.dll");
    if (hDwm) {
        typedef HRESULT (WINAPI *PFN_DwmSetWindowAttribute)(HWND, DWORD, LPCVOID, DWORD);
        PFN_DwmSetWindowAttribute pfnDwm =
            (PFN_DwmSetWindowAttribute)GetProcAddress(hDwm, "DwmSetWindowAttribute");
        if (pfnDwm) {
            DWORD pref = 2; /* DWMWCP_ROUND */
            pfnDwm(hwnd, 33 /* DWMWA_WINDOW_CORNER_PREFERENCE */, &pref, sizeof(pref));
        }
        FreeLibrary(hDwm);
    }

    g_start_tick = GetTickCount();
    ShowWindow(hwnd, SW_SHOW);
    UpdateWindow(hwnd);
    SetTimer(hwnd, TIMER_ID_ANIM, 35, NULL);

    HANDLE hThread = CreateThread(NULL, 0, monitor_thread_proc, hwnd, 0, NULL);
    if (hThread) CloseHandle(hThread);

    MSG msg;
    while (GetMessageW(&msg, NULL, 0, 0) > 0) {
        TranslateMessage(&msg);
        DispatchMessageW(&msg);
    }

    if (g_engine_proc) CloseHandle(g_engine_proc);
    WSACleanup();
    return 0;
}
