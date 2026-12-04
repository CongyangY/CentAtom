@echo off
chcp 65001 >nul
title CentAtom Desktop Studio
cd /d "%~dp0"
if exist "%~dp0CentAtom.exe" (
    "%~dp0CentAtom.exe" gui
) else (
    python -m centatom gui
)
