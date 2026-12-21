"""Build the offline Windows ZIP using an unmodified uv-managed CPython runtime."""

import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    runtime = args.runtime.resolve()
    wheel = args.wheel.resolve()
    output = args.output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        parser.error("Output already exists")
    if not (runtime / "python.exe").is_file() or not (runtime / "LICENSE.txt").is_file():
        parser.error("Supply the Windows x64 CPython 3.11 install directory")

    with tempfile.TemporaryDirectory(prefix="primer-build-", dir=output.parent) as temporary:
        staging = Path(temporary)
        package = staging / output.stem
        package.mkdir()
        shutil.copytree(
            runtime, package / "runtime",
            ignore=shutil.ignore_patterns("__pycache__", "Scripts", "site-packages"),
        )
        python = package / "runtime" / "python.exe"
        subprocess.run([
            str(python), "-I", "-B", "-c",
            "import struct, sys; assert sys.platform == 'win32' and "
            "sys.version_info[:2] == (3, 11) and struct.calcsize('P') == 8",
        ], check=True)
        subprocess.run([
            "uv", "pip", "install", "--python", str(python),
            "--target", str(package / "runtime" / "Lib" / "site-packages"),
            "--only-binary", ":all:", "--index-url", "https://pypi.org/simple",
            "-r", str(ROOT / "requirements-lock.txt"), str(wheel),
        ], check=True)
        for filename in ("run.bat", "LICENSE", "CHANGELOG.md", "requirements-lock.txt"):
            shutil.copy2(ROOT / filename, package / filename)
        (package / "scripts").mkdir()
        shutil.copy2(ROOT / "scripts" / "windows_start.py", package / "scripts")
        shutil.copy2(ROOT / "docs" / "WINDOWS.md", package / "安装说明.md")
        archive = staging / output.name
        site = package / "runtime" / "Lib" / "site-packages"
        test_key = site / "tornado" / "test" / "test.key"
        with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=3) as zf:
            for path in sorted(package.rglob("*")):
                relative = path.relative_to(package)
                if not path.is_file() or "__pycache__" in relative.parts:
                    continue
                # Local wheel provenance and generated entry points carry build-time paths.
                if path == test_key or path.name == "direct_url.json" or path.is_relative_to(site / "Scripts") or path.is_relative_to(site / "bin"):
                    continue
                if path.name == "RECORD" and path.parent.parent == site:
                    lines = path.read_bytes().splitlines(keepends=True)
                    omitted = (b"/direct_url.json", b"tornado/test/test.key")
                    content = b"".join(line for line in lines if not line.split(b",", 1)[0].endswith(omitted))
                    zf.writestr(path.relative_to(staging).as_posix(), content)
                else:
                    zf.write(path, path.relative_to(staging))
        archive.replace(output)


if __name__ == "__main__":
    main()
