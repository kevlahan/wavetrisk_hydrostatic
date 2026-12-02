"""Package the checkout's control sources for a private native build."""
from pathlib import Path
import subprocess
import sys
import tarfile


def package(destination):
    root = Path(__file__).resolve().parents[3]
    driver = Path('test/climate/climate.f90')
    paths = subprocess.check_output(
        ['git', 'ls-files', '-z', '--', 'Makefile', 'src', str(driver),
         'test/climate/test_case_module.f90', 'test/climate/test_case.in'], cwd=root,
    )
    with tarfile.open(destination, 'x:gz') as bundle:
        for name in paths.decode().split('\0')[:-1]:
            path = root / name
            if path.is_symlink():
                continue
            if name == str(driver):
                path = root / driver.parent / 'control160' / driver.name
            bundle.add(path, arcname=name, recursive=False)


if __name__ == '__main__':
    package(sys.argv[1])
