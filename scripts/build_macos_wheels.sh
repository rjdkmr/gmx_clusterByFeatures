#!/bin/bash
set -e -o pipefail -x

CWD=`pwd`

brew install gcc@14
brew install libomp
brew install gsl
brew install fftw
brew install pyenv
brew install eigen
brew cleanup

eval "$(pyenv init -)"

select_latest_python() {
    awk -v version="$1" '
        $1 ~ /^[0-9]+[.][0-9]+[.][0-9]+$/ {
            split($1, parts, ".")
            if (parts[1] "." parts[2] == version) print $1
        }
    ' | sort -t. -k3,3n | tail -n 1
}

PYVERS=("3.9" "3.10" "3.11" "3.12" "3.13" "3.14")
PYTHONS=()
for PYVER in "${PYVERS[@]}"
do
    PYTHON_VERSION="$(pyenv install --list | select_latest_python "$PYVER")"
    if [ -z "$PYTHON_VERSION" ]; then
        echo "No stable Python $PYVER release found in pyenv" >&2
        exit 1
    fi
    pyenv install "$PYTHON_VERSION"
    pyenv global "$PYTHON_VERSION"
    PYTHONS+=("$PYTHON_VERSION")
    echo "$PYTHON_VERSION"
    echo $(python --version)
    python -m pip install --upgrade pip
    python -m pip install -r ${CWD}/dev-requirements.txt
    python -m pip install delocate
done
pyenv global system

cd external
mkdir gmx_installed 
cd gromacs

if [ -d build ]; then
    rm -rf build
fi

mkdir build
cd build

export LDFLAGS="-L/usr/local/opt/libomp/lib"
export CPPFLAGS="-I/usr/local/opt/libomp/include"

export GMX_INSTALL=${CWD}/external/gmx_installed
export GMX_SRC=${CWD}/external/gromacs

export CC=gcc-14
export CXX=g++-14
cmake -DCMAKE_CC_COMIPLER=gcc-14 -DCMAKE_CXX_COMIPLER=g++-14 -DGMX_SIMD=NONE -DGMX_GPU=off -DGMXAPI=OFF -DGMX_INSTALL_LEGACY_API=on -DGMX_FFT_LIBRARY=fftpack -DCMAKE_INSTALL_PREFIX=${GMX_INSTALL} ..
make
make install

cd $CWD

mkdir wheels
mkdir fixed_wheels
for PYTHON in ${PYTHONS[@]}
do
    pyenv global $PYTHON
    echo $(python --version)
    GMX_INSTALL=${GMX_INSTALL} GMX_SRC=${GMX_SRC} python -m pip install -v --no-deps --no-cache-dir .
    # otool -L build/lib.*/gmx_clusterByFeatures/*.so
    install_name_tool -change @rpath/libgromacs.2.dylib ${GMX_INSTALL}/lib/libgromacs.dylib build/lib.*/gmx_clusterByFeatures/*.so
    GMX_INSTALL=${GMX_INSTALL} GMX_SRC=${GMX_SRC} python -m pip wheel -v -w temp_wheels/ --no-deps --no-cache-dir .
    python -m pip uninstall -y gmx_clusterByFeatures
    python -m pip install -v --no-deps --no-cache-dir temp_wheels/*.whl
    cp temp_wheels/*.whl wheels/.
    rm -rf build
    rm -rf temp_wheels
done

delocate-listdeps wheels/*.whl
delocate-wheel -w fixed_wheels -v wheels/*.whl
delocate-listdeps fixed_wheels/*.whl
pyenv global system

ls -lrt fixed_wheels/

if [ -n "${GITHUB_ENV:-}" ]; then
    echo "PYTHONS=${PYTHONS[*]}" >> "$GITHUB_ENV"
fi
