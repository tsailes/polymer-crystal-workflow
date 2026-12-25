# SPDX-License-Identifier: GPL-2.0-or-later
"""Check the two alternatives on temporary source copies and run ATM derivatives."""

import argparse
import ctypes as ct
import hashlib
import json
import os
import sys
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
CUDA = HERE / "pa6_atm.cu"
SOURCES = json.loads((HERE / "sources.json").read_text(encoding="utf-8"))


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_tree(path, target):
    expected = SOURCES[target]
    for name, sha in expected.items():
        require(digest(path / name) == sha, f"{target}: unexpected content in {name}")


def check_patches(source):
    """Use a disposable Git repo. Never run git apply in the supplied checkout."""
    check_tree(source, "base")
    for target in ("cache-only", "pa6-atm-cuda"):
        patch = HERE / (target + ".patch")
        with tempfile.TemporaryDirectory() as temp:
            tree = Path(temp)
            subprocess.run(["git", "init", "-q", str(tree)], check=True)

            def apply(*options):
                subprocess.run(
                    [
                        "git",
                        "-c",
                        "core.autocrlf=false",
                        "apply",
                        "--whitespace=error-all",
                        *options,
                        str(patch),
                    ],
                    cwd=tree,
                    check=True,
                )

            for name in SOURCES["base"]:
                dest = tree / name
                dest.parent.mkdir(exist_ok=True, parents=True)
                dest.write_bytes((source / name).read_bytes())
            apply("--check")
            apply()
            check_tree(tree, target)
            if target == "pa6-atm-cuda":
                require(
                    (tree / "src/pa6_atm.cu").read_bytes() == CUDA.read_bytes(),
                    "CUDA mirror mismatch",
                )
            apply("--reverse")
            check_tree(tree, "base")
            require(
                not (tree / "src/pa6_atm.cu").exists(),
                "CUDA source survived reverse apply",
            )
            print(f"{target}: applied, verified all source digests and reversed")


def compile_kernel(args, work):
    so = work / "libpa6_atm.so"
    if args.cuda:
        cmd = [
            "nvcc",
            "-std=c++17",
            "-O3",
            "-shared",
            "-Xcompiler",
            "-fPIC",
            "-arch=" + args.arch,
        ]
    elif os.name == "nt":
        # Native Windows host check using Zig's LLVM toolchain and the system CRT.
        # Only the math declarations and DLL export decoration differ from Linux.
        src = CUDA.read_text(encoding="utf-8").replace(
            "#include <cmath>",
            'extern "C" double pow(double,double);\nextern "C" double sqrt(double);',
        )
        src = src.replace(
            'extern "C" int pa6_atm', 'extern "C" __declspec(dllexport) int pa6_atm'
        )
        (work / "win.cpp").write_text(src, encoding="utf-8")
        (work / "math.def").write_text(
            "LIBRARY msvcrt.dll\nEXPORTS\npow\nsqrt\nmemset\nmemcpy\n", encoding="ascii"
        )
        for cmd in (
            ["zig", "dlltool", "-m", "i386:x86-64", "-d", "math.def", "-l", "math.lib"],
            [
                "zig",
                "clang",
                "-DCHECK_HOST",
                "-target",
                "x86_64-windows-gnu",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-fno-exceptions",
                "-fno-stack-protector",
                "-fno-rtti",
                "-c",
                "win.cpp",
                "-o",
                "atm.obj",
            ],
            [
                "zig",
                "lld-link",
                "/dll",
                "/noentry",
                "/nodefaultlib",
                "/out:pa6_test.dll",
                "atm.obj",
                "math.lib",
            ],
        ):
            subprocess.run(cmd, cwd=work, check=True)
        return work / "pa6_test.dll"
    else:
        cmd = [
            os.environ.get("CXX", "g++"),
            "-x",
            "c++",
            "-std=c++17",
            "-O3",
            "-DCHECK_HOST",
            "-shared",
            "-fPIC",
        ]
    subprocess.run(cmd + [str(CUDA), "-o", str(so)], cwd=work, check=True)
    return so


def exercise(path):
    from derivatives import nonperiodic, periodic

    lib = ct.CDLL(str(path))
    call = lib.pa6_atm
    call.argtypes = [ct.c_int] * 3 + [ct.c_double] * 3 + [ct.c_void_p] * 5
    call.restype = ct.c_int
    for n, npair, ncell, limit in (
        (0, 1, 1, 1.0),
        (513, 1, 1, 1.0),
        (1, 0, 1, 1.0),
        (1, 1, 10001, 1.0),
        (1, 1, 1, 40.0**6),
    ):
        require(
            call(n, npair, ncell, 1600.0, limit, 1.0, *([None] * 5)) == 2,
            "ABI guard regression",
        )
    nonperiodic(path)
    periodic(path)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable all derivative assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--source", type=Path, help="clean CP2K 2026.2 source root (read-only)"
    )
    opt = p.add_mutually_exclusive_group()
    opt.add_argument(
        "--patches-only",
        action="store_true",
        help="check the patches without a compiler or NumPy",
    )
    opt.add_argument(
        "--cuda",
        action="store_true",
        help="build using nvcc and test on the GPU under Linux",
    )
    opt.add_argument(
        "--library", type=Path, help="test an already compiled kernel library"
    )
    p.add_argument("--arch", default="sm_120", help="CUDA architecture passed to nvcc")
    args = p.parse_args()
    require(
        digest(CUDA) == SOURCES["pa6-atm-cuda"]["src/pa6_atm.cu"], "unrecognized kernel"
    )
    if args.source:
        check_patches(args.source.resolve())
    if args.patches_only:
        if not args.source:
            p.error("--patches-only requires --source")
        return
    if args.library:
        exercise(args.library.resolve(strict=True))
    else:
        with tempfile.TemporaryDirectory() as folder:
            path = compile_kernel(args, Path(folder))
            # Run in a child process so the DLL is unloaded before cleanup on Windows.
            subprocess.run(
                [sys.executable, str(Path(__file__).resolve()), "--library", str(path)],
                check=True,
            )


if __name__ == "__main__":
    main()
