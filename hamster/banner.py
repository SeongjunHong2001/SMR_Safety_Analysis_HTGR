"""HAMSTER startup artwork, with an ASCII fallback for redirected output."""

from __future__ import annotations

import os
import shutil
import sys


PALETTE = {
    "0": None,
    "1": (246, 229, 196),  # Cream
    "2": (255, 249, 233),  # Eye highlight
    "3": (44, 33, 29),     # Eye
    "4": (112, 68, 55),    # Nose
    "5": (233, 164, 154),  # Cheek
    "6": (203, 146, 84),   # Golden fur
    "7": (232, 185, 129),  # Paw
    "8": (103, 69, 47),    # Outline
    "9": (173, 117, 64),   # Sunflower seed
}

HAMSTER = [
    "000000000000000000000000",
    "000088880000000888800000",
    "000866668000008666680000",
    "008655566888886655568000",
    "008655666666666655568000",
    "000866666666666666680000",
    "008666666666666666668000",
    "086666666666666666666800",
    "086662266666662266666800",
    "866623366666623366666680",
    "866623366666623366666680",
    "866666666444666666666680",
    "865556661131166655566680",
    "865556611111116655566680",
    "086666111111111666666800",
    "086661111111111166666800",
    "866611177111771116666680",
    "866111177999771111666680",
    "866111111999111111666680",
    "866111111191111111666680",
    "086611111111111116666800",
    "008661111111111166668000",
    "000888771111177888800000",
    "000008778888877800000000",
]

LOGO = [
    "### ###  #####  ###   ###  #######  ########  ########  #######",
    "### ### ### ### #### ####  ###         ###    ###       ###  ###",
    "####### ### ### #########  #######     ###    ######    #######",
    "### ### ####### ### # ###      ###     ###    ###       ### ###",
    "### ### ### ### ###   ###  #######     ###    ########  ###  ###",
]


def render_pixel(top: str, bottom: str, *, color=True) -> str:
    if not color:
        return '#' if top != '0' or bottom != '0' else ' '
    fg = PALETTE[top]
    bg = PALETTE[bottom]

    if fg is None and bg is None:
        return " "

    if fg is None:
        r, g, b = bg
        return f"\033[38;2;{r};{g};{b}m▄\033[0m"

    if bg is None:
        r, g, b = fg
        return f"\033[38;2;{r};{g};{b}m▀\033[0m"

    return (
        f"\033[38;2;{fg[0]};{fg[1]};{fg[2]}m"
        f"\033[48;2;{bg[0]};{bg[1]};{bg[2]}m"
        "▀\033[0m"
    )


def print_banner() -> None:
    color = sys.stdout.isatty() and 'NO_COLOR' not in os.environ
    if color and os.name == 'nt':
        import ctypes
        from ctypes import wintypes
        kernel = ctypes.WinDLL('kernel32', use_last_error=True)
        kernel.GetStdHandle.restype = wintypes.HANDLE
        kernel.GetConsoleMode.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD)]
        kernel.SetConsoleMode.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        handle = kernel.GetStdHandle(-11)
        mode = wintypes.DWORD()
        color = bool(kernel.GetConsoleMode(handle, ctypes.byref(mode)) and
                     kernel.SetConsoleMode(handle, mode.value | 0x0004))
    text = [""] * 12

    for i, line in enumerate(LOGO):
        text[i + 2] = line

    text[8] = "High-temperature Analysis and Modeling of"
    text[9] = "Systems and Transients in Engineering Reactors"
    text[10] = "SMR Safety Analysis Team Project"
    text[11] = "High-Temperature Gas-Cooled Reactor (HTGR)"

    width = 28 + max(map(len, LOGO))
    sprites = [
        "".join(
            render_pixel(a, b, color=color)
            for a, b in zip(HAMSTER[i], HAMSTER[i + 1])
        )
        for i in range(0, len(HAMSTER), 2)
    ]
    if shutil.get_terminal_size().columns >= width:
        print("~" * width)
        for i, sprite in enumerate(sprites):
            print(sprite + "    " + text[i])
        print("=" * width)
    else:
        narrow_width = max(map(len, LOGO))
        print("~" * narrow_width)
        for sprite in sprites:
            print(sprite)
        for line in LOGO:
            print(line)
        for line in text[8:]:
            print(line)
        print("=" * narrow_width)
