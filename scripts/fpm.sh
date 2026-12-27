#!/bin/sh
# fpm without a limit on the stack. Called by the pixi tasks.
# do concurrent with reduce gives every thread its own grid, and ifx puts it on the stack. With the usual 8 MB a program
# crashes at about 250 000 nodes. If a program is started directly, first run: ulimit -s unlimited
ulimit -s unlimited 2>/dev/null || echo "fortMPM: the stack stays limited to $(ulimit -s) kB, so very large grids may crash" >&2
exec fpm "$@"
