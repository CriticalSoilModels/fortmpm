#!/bin/sh
# Runs fpm in gui/ with the settings qt-fortran needs for its C++ part. Called by the pixi tasks: pixi run gui
set -e
cd "$(dirname "$0")"
QT="Qt6Core Qt6Gui Qt6Widgets Qt6OpenGL Qt6OpenGLWidgets Qt6Svg Qt6Network"
libdir="$(pkg-config --variable=libdir Qt6Core)"
export FPM_CXX=g++
export FPM_CXXFLAGS="-std=c++17 -fPIC $(pkg-config --cflags $QT) -I$CONDA_PREFIX/include"
export FPM_LDFLAGS="$FPM_LDFLAGS -L$libdir -Wl,-rpath,$libdir -Wl,-rpath-link,$libdir"
# More threads make a model this small slower
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
exec ../scripts/fpm.sh "$@"
