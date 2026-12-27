! Films of 2D particles as one web page, an .html file: double click it, and it opens in the browser. Nothing is downloaded.
! The particles are drawn again at every zoom, so they stay sharp, unlike in a GIF. A graph of the run can be drawn under them,
! in step with the particles.
!
! The page has a play button, a time slider, the speed and a button to undo the zoom. Also: space = play or pause, arrow
! keys = one picture back or on, click in the graph = go to that time. Add #t=2.5 to the address to open it paused at 2.5 s.
!
! The file holds the positions in all pictures, as whole numbers, and a script that draws them. Not an .svg: image viewers open
! those, and they do not run scripts.
module mod_mpm_film
   use mod_mpm_kinds, only: wp
   use mod_mpm_analysis, only: frames_2d_t, make_folder, MAX_FPS
   implicit none
   private
   public :: film_particles

   integer, parameter :: FINE = 100000        ! positions are stored in 1/FINE of the width of the picture
   integer, parameter :: N_SCALE = 21         ! steps in the colour scale
   integer, parameter :: N_CATEGORY = 10      ! colours for bodies and for the lines of the graph; the page's script lists them

contains

   subroutine film_particles(filename, frames, x_min, x_max, title, particle_size, bodies, value_label, seconds, history, &
                             history_names, history_label)
      character(*),      intent(in) :: filename              !! must end in .html; its folder is made if needed
      type(frames_2d_t), intent(in) :: frames
      real(wp),          intent(in) :: x_min(2), x_max(2)    !! corners of the picture
      character(*),      intent(in) :: title                 !! the time is added to it
      real(wp),          intent(in) :: particle_size         !! diameter of a particle in the picture, m
      logical,           intent(in), optional :: bodies      !! .true.: frames%values are the numbers of the bodies, from 1
      character(*),      intent(in), optional :: value_label !! name and unit of frames%values, for the colour scale
      real(wp),          intent(in), optional :: seconds     !! how long the film takes; left out: as long as the run
      real(wp),          intent(in), optional :: history(:, 0:)   !! graph: one row per line, one column per step of the run
      character(*),      intent(in), optional :: history_names(:) !! names of its lines
      character(*),      intent(in), optional :: history_label    !! name and unit of its y axis

      real(wp) :: scale, low, high, duration
      integer  :: io, f, k, n, np, step, every
      logical  :: has_bodies
      integer,      allocatable :: xy(:,:), colour(:)
      character(:), allocatable :: letters

      n = len_trim(filename)
      if (n < 6) error stop "film_particles: filename must end in .html"
      if (filename(n-4:n) /= ".html") error stop "film_particles: filename must end in .html"
      n = frames%next - 1
      if (n < 0) error stop "film_particles: no pictures were recorded"

      has_bodies = .false.
      if (present(bodies)) has_bodies = bodies
      np       = size(frames%x, 2)
      duration = max(frames%time(n), tiny(1.0_wp))
      if (present(seconds)) duration = seconds
      every = max(1, ceiling(n/(duration*MAX_FPS)))       ! more pictures than a screen shows: leave some out
      n     = n - modulo(n, every)
      low  = minval(frames%values(:, 0:n))
      high = maxval(frames%values(:, 0:n))
      if (.not. high > low) high = low + 1.0_wp

      call make_folder(filename)
      open(newunit=io, file=trim(filename), status="replace", action="write", access="stream", form="formatted")
      call write_page_top(io)

      ! ---- The run --------------------------------------------------------------------------
      call write_text(io, "title", title)
      call write_numbers(io, "time", frames%time(0:n:every))
      call write_numbers(io, "corners", [x_min, x_max])
      call write_numbers(io, "numbers", [duration, particle_size, low, high])
      write(io, '(a, i0, a)') 'const fine = ', FINE, ';'
      if (has_bodies) then
         write(io, '(a, i0, a)') 'const bodies = true, n_colours = ', N_CATEGORY, ';'
      else
         write(io, '(a, i0, a)') 'const bodies = false, n_colours = ', N_SCALE, ';'
      end if
      if (present(value_label)) then
         call write_text(io, "value_label", value_label)
      else
         call write_text(io, "value_label", "")
      end if

      ! Positions, from the bottom left corner: a line of text per picture
      allocate(xy(2, np), colour(np))
      scale = FINE/(x_max(1) - x_min(1))
      write(io, '(a)') 'const positions = ['
      do f = 0, n, every
         xy(1, :) = nint(scale*(frames%x(1, :, f) - x_min(1)))
         xy(2, :) = nint(scale*(frames%x(2, :, f) - x_min(2)))
         write(io, '(a)', advance="no") '"'
         write(io, '(*(i0, :, " "))', advance="no") xy
         write(io, '(a)') '",'
      end do
      write(io, '(a)') '];'

      ! The colour of every particle: a letter, from A on
      allocate(character(np) :: letters)
      write(io, '(a)') 'const colours = ['
      do f = 0, n, every
         if (has_bodies) then
            colour = modulo(nint(frames%values(:, f)) - 1, N_CATEGORY)
         else
            colour = nint((N_SCALE - 1)*(frames%values(:, f) - low)/(high - low))
         end if
         do k = 1, np
            letters(k:k) = achar(iachar("A") + colour(k))
         end do
         write(io, '(a)') '"'//letters//'",'
         if (has_bodies) exit                             ! the same in every picture
      end do
      write(io, '(a)') '];'

      ! The lines of the graph, at the times of the pictures
      write(io, '(a)') 'const lines = ['
      if (present(history)) then
         do k = 1, size(history, 1)
            write(io, '(a)', advance="no") '['
            do f = 0, n, every
               step = nint(real(f, wp)*frames%n_steps/frames%n_frames)
               write(io, '(es14.6e3, a)', advance="no") history(k, step), ","
            end do
            write(io, '(a)') '],'
         end do
      end if
      write(io, '(a)') '];'
      write(io, '(a)') 'const line_names = ['
      if (present(history_names)) then
         do k = 1, size(history_names)
            write(io, '(a)') '"'//escaped(trim(history_names(k)))//'",'
         end do
      end if
      write(io, '(a)') '];'
      if (present(history_label)) then
         call write_text(io, "line_label", history_label)
      else
         call write_text(io, "line_label", "")
      end if

      call write_page_script(io)
      close(io)
      print '(a)', "Wrote "//trim(filename)//": double click it to play it in the browser"
   end subroutine film_particles

   subroutine write_text(io, name, text)
      integer,      intent(in) :: io
      character(*), intent(in) :: name, text
      write(io, '(a)') 'const '//name//' = "'//escaped(text)//'";'
   end subroutine write_text

   subroutine write_numbers(io, name, values)
      integer,      intent(in) :: io
      character(*), intent(in) :: name
      real(wp),     intent(in) :: values(:)
      integer :: i

      write(io, '(a)', advance="no") 'const '//name//' = ['
      do i = 1, size(values)
         write(io, '(es16.8e3, a)', advance="no") values(i), ","
      end do
      write(io, '(a)') '];'
   end subroutine write_numbers

   pure function escaped(text) result(safe)
      !! Text for between double quotes in the page's script.
      character(*), intent(in)  :: text
      character(:), allocatable :: safe
      integer :: i

      safe = ""
      do i = 1, len(text)
         select case (text(i:i))
         case ('"', "\")
            safe = safe//"\"//text(i:i)
         case ("<")                                       ! or a tag in the text could end the script
            safe = safe//"\u003c"
         case default
            safe = safe//text(i:i)
         end select
      end do
   end function escaped

   subroutine write_lines(io, lines)
      integer,      intent(in) :: io
      character(*), intent(in) :: lines(:)
      integer :: i

      do i = 1, size(lines)
         write(io, '(a)') trim(lines(i))
      end do
   end subroutine write_lines

   subroutine write_page_top(io)
      !! The page itself: buttons and places to draw in.
      integer, intent(in) :: io

      call write_lines(io, [character(120) :: &
         '<!DOCTYPE html>', &
         '<html lang="en"><head><meta charset="utf-8"><title>fortMPM</title>', &
         '<style>', &
         'body {margin: 0; height: 100vh; display: flex; flex-direction: column; font: 15px sans-serif; color: #111; ', &
         '      background: white}', &
         '#bar {display: flex; gap: 10px; align-items: center; padding: 8px 14px; background: #f0f0ec}', &
         '#bar input {flex: 1} button, select {font: inherit; padding: 3px 12px} #play {width: 90px}', &
         '#now {width: 90px; text-align: right; font-variant-numeric: tabular-nums}', &
         '#hint {padding: 5px 14px; color: #555} canvas {display: block; width: 100%}', &
         '#picture {flex: 1; min-height: 0; cursor: grab} #graph {height: 230px; cursor: pointer}', &
         '#error {color: #b00020; padding: 0 14px}', &
         '</style></head><body>', &
         '<div id="bar"><button id="play">Pause</button><input id="slider" type="range" min="0" value="0">', &
         '<span id="now"></span>', &
         '<select id="speed"><option value="0.1">0.1 x</option><option value="0.25">0.25 x</option>', &
         '<option value="0.5">0.5 x</option><option value="1" selected>1 x</option><option value="2">2 x</option>', &
         '<option value="4">4 x</option></select><button id="reset">Reset zoom</button></div>', &
         '<div id="hint">Mouse wheel over the picture: zoom. Drag: move. Space: play or pause. Arrow keys: one picture', &
         'back or on. Click in the graph: go to that time.</div>', &
         '<div id="error"></div><canvas id="picture"></canvas><canvas id="graph"></canvas>', &
         '<script>', &
         'window.onerror = m => { document.getElementById("error").textContent = "This film cannot be shown: " + m; };'])
   end subroutine write_page_top

   subroutine write_page_script(io)
      !! The part of the script that is the same in every film.
      integer, intent(in) :: io

      call write_lines(io, [character(132) :: &
         'const by_id = id => document.getElementById(id), picture = by_id("picture"), graph = by_id("graph");', &
         'const slider = by_id("slider"), n_last = time.length - 1, t_end = time[n_last];', &
         'const [duration, size, low, high] = numbers, [x_min, y_min, x_max, y_max] = corners;', &
         'const category = ["#2a78d6", "#d64545", "#2f9e57", "#e08a1e", "#8a55c8", "#8c5a3c", "#d668a8", "#6f6f6f",', &
         '                  "#a8a11e", "#1ba6b5"];', &
         'document.title = title; slider.max = n_last;', &
         'if (!lines.length) graph.style.display = "none";', &
         '', &
         '// Colour scale: dark blue, green, yellow', &
         'function scale_colour(s) {', &
         '  const c = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];', &
         '  const k = Math.min(3, Math.floor(4*s));', &
         '  return "rgb(" + c[k].map((v, i) => Math.round(v + (4*s - k)*(c[k + 1][i] - v))).join() + ")";', &
         '}', &
         'const colour = i => bodies ? category[i] : scale_colour(i/(n_colours - 1));', &
         '', &
         '// Round numbers for an axis from a to b, about n of them', &
         'function ticks(a, b, n) {', &
         '  const raw = (b - a)/n, p = 10**Math.floor(Math.log10(raw));', &
         '  const step = [1, 2, 5, 10].map(m => m*p).find(s => s >= 0.99*raw), all = [];', &
         '  for (let k = Math.ceil(a/step - 1e-9); k*step <= b + 1e-9*step; k++) all.push(k*step);', &
         '  return all;', &
         '}', &
         'const label = v => String(Number(v.toPrecision(6)));', &
         '', &
         '// The numbers of a picture: read when first needed, then kept', &
         'const read = [];', &
         'function points(f) {', &
         '  if (!read[f]) read[f] = Int32Array.from(positions[f].split(" "), Number);', &
         '  return read[f];', &
         '}', &
         '', &
         '// A canvas with as many dots as the screen has, so that everything is sharp', &
         'function prepare(canvas) {', &
         '  const r = window.devicePixelRatio || 1, w = canvas.clientWidth, h = canvas.clientHeight;', &
         '  if (canvas.width != Math.round(w*r) || canvas.height != Math.round(h*r)) {', &
         '    canvas.width = Math.round(w*r); canvas.height = Math.round(h*r);', &
         '  }', &
         '  const c = canvas.getContext("2d");', &
         '  c.setTransform(r, 0, 0, r, 0, 0); c.clearRect(0, 0, w, h);', &
         '  c.font = "14px sans-serif"; c.lineWidth = 1; c.fillStyle = c.strokeStyle = "black"; c.textBaseline = "middle";', &
         '  return [c, w, h];', &
         '}', &
         'function text(c, words, x, y, align) { c.textAlign = align; c.fillText(words, x, y); }', &
         'function line(c, xa, ya, xb, yb) { c.beginPath(); c.moveTo(xa, ya); c.lineTo(xb, yb); c.stroke(); }', &
         '', &
         '// ---- Particles. view: the middle of the picture in m, and how far it is zoomed in', &
         'const whole = {x: (x_min + x_max)/2, y: (y_min + y_max)/2, zoom: 1};', &
         'let view = {...whole};', &
         'function layout() {', &
         '  const w = picture.clientWidth, h = picture.clientHeight, right = bodies || !value_label ? 25 : 110;', &
         '  const room_w = w - 65 - right, room_h = h - 75;', &
         '  const fit = Math.min(room_w/(x_max - x_min), room_h/(y_max - y_min));', &
         '  const bw = fit*(x_max - x_min), bh = fit*(y_max - y_min), left = 65 + (room_w - bw)/2, top = 38 + (room_h - bh)/2;', &
         '  const s = fit*view.zoom;', &
         '  return {left, top, bw, bh, s, px: x => left + bw/2 + (x - view.x)*s, py: y => top + bh/2 - (y - view.y)*s,', &
         '          x_at: p => view.x + (p - left - bw/2)/s, y_at: p => view.y - (p - top - bh/2)/s};', &
         '}', &
         'function draw_picture(f) {', &
         '  const [c] = prepare(picture), g = layout(), xy = points(f), letters = colours[bodies ? 0 : f];', &
         '  const {left, top, bw, bh} = g, r = Math.max(0.6, size*g.s/2), k = (x_max - x_min)/fine;', &
         '  c.save(); c.beginPath(); c.rect(left, top, bw, bh); c.clip();', &
         '  const groups = Array.from({length: n_colours}, () => []);', &
         '  for (let p = 0; p < letters.length; p++) groups[letters.charCodeAt(p) - 65].push(p);', &
         '  groups.forEach((group, i) => {', &
         '    if (!group.length) return;', &
         '    c.fillStyle = colour(i); c.beginPath();', &
         '    for (const p of group) {', &
         '      const x = g.px(x_min + k*xy[2*p]), y = g.py(y_min + k*xy[2*p + 1]);', &
         '      if (x < left - r || x > left + bw + r || y < top - r || y > top + bh + r) continue;', &
         '      c.moveTo(x + r, y); c.arc(x, y, r, 0, 2*Math.PI);', &
         '    }', &
         '    c.fill();', &
         '  });', &
         '  c.fillStyle = "black"; c.lineWidth = 2;  // edge of the domain, seen after a zoom', &
         '  c.strokeRect(g.px(x_min), g.py(y_max), g.s*(x_max - x_min), g.s*(y_max - y_min));', &
         '  c.restore();', &
         '  c.strokeRect(left, top, bw, bh);', &
         '  for (const v of ticks(g.x_at(left), g.x_at(left + bw), Math.max(2, bw/110))) {', &
         '    line(c, g.px(v), top + bh, g.px(v), top + bh + 5); text(c, label(v), g.px(v), top + bh + 15, "center");', &
         '  }', &
         '  for (const v of ticks(g.y_at(top + bh), g.y_at(top), Math.max(2, bh/70))) {', &
         '    line(c, left - 5, g.py(v), left, g.py(v)); text(c, label(v), left - 9, g.py(v), "right");', &
         '  }', &
         '  text(c, "x, y in m", left + bw, top + bh + 31, "right");', &
         '  if (!bodies && value_label) {', &
         '    const x = left + bw + 18, h = bh/n_colours;', &
         '    for (let i = 0; i < n_colours; i++) {', &
         '      c.fillStyle = colour(i); c.fillRect(x, top + bh - (i + 1)*h, 14, h + 0.5);', &
         '    }', &
         '    c.fillStyle = "black";', &
         '    for (const v of ticks(low, high, 5)) text(c, label(v), x + 19, top + bh*(1 - (v - low)/(high - low)), "left");', &
         '    text(c, value_label, x + 85, top - 13, "right");', &
         '  }', &
         '  c.font = "18px sans-serif"; text(c, title + ", t = " + time[f].toFixed(2) + " s", left + bw/2, 18, "center");', &
         '}', &
         '', &
         '// ---- Graph: pale for the whole run, strong up to now', &
         'const g_left = 75, g_right = 25, g_top = 30, g_bottom = 42;', &
         'const all = lines.flat(), v_low = Math.min(0, ...all), v_top = Math.max(0, ...all);', &
         'const v_high = v_top > v_low ? v_low + 1.05*(v_top - v_low) : v_low + 1;', &
         'function draw_graph(f) {', &
         '  if (!lines.length) return;', &
         '  const [c, w, h] = prepare(graph), gw = w - g_left - g_right, gh = h - g_top - g_bottom;', &
         '  const gx = t => g_left + t/t_end*gw, gy = v => g_top + gh*(v_high - v)/(v_high - v_low);', &
         '  c.strokeStyle = "#dddddd";', &
         '  for (const v of ticks(v_low, v_high, 4)) {', &
         '    line(c, g_left, gy(v), g_left + gw, gy(v)); text(c, label(v), g_left - 9, gy(v), "right");', &
         '  }', &
         '  for (const v of ticks(0, t_end, 8)) {', &
         '    line(c, gx(v), g_top, gx(v), g_top + gh); text(c, label(v), gx(v), g_top + gh + 13, "center");', &
         '  }', &
         '  text(c, "time (s)", g_left + gw/2, h - 10, "center"); text(c, line_label, g_left, 13, "left");', &
         '  let x = g_left + gw;', &
         '  for (let k = lines.length - 1; k >= 0; k--) {', &
         '    const curve = last => {', &
         '      c.beginPath();', &
         '      for (let i = 0; i <= last; i++) c.lineTo(gx(time[i]), gy(lines[k][i]));', &
         '      c.stroke();', &
         '    };', &
         '    c.strokeStyle = c.fillStyle = k == lines.length - 1 && k > 0 ? "black" : category[k % category.length];', &
         '    c.lineWidth = 1; c.globalAlpha = 0.25; curve(n_last);', &
         '    c.lineWidth = 2; c.globalAlpha = 1; curve(f);', &
         '    const name = line_names[k] || "";', &
         '    text(c, name, x, 13, "right"); x -= c.measureText(name).width + 24;', &
         '  }', &
         '  c.strokeStyle = "#888888"; c.lineWidth = 1; line(c, gx(time[f]), g_top, gx(time[f]), g_top + gh);', &
         '}', &
         '', &
         '// ---- Play. at: the place in the film, in pictures', &
         'let at = 0, playing = true, last = null, stale = true, shown = -1;', &
         'const start = /t=([\d.]+)/.exec(location.hash);', &
         'if (start) { at = Math.min(1, start[1]/t_end)*n_last; playing = false; }', &
         'function set_playing(yes) { playing = yes; by_id("play").textContent = yes ? "Pause" : "Play"; }', &
         'function go_to(f) { at = Math.max(0, Math.min(n_last, f)); }', &
         'function tick(now) {', &
         '  // A page in the background gets no ticks: do not jump when it comes back', &
         '  const passed = last === null ? 0 : Math.min(0.25, (now - last)/1000);', &
         '  if (playing) at += passed/duration*n_last*by_id("speed").value;', &
         '  last = now;', &
         '  if (at > n_last) at = playing ? 0 : n_last;', &
         '  const f = Math.floor(at + 1e-6);', &
         '  if (f != shown || stale) {', &
         '    shown = f; stale = false;', &
         '    draw_picture(f); draw_graph(f); slider.value = f; by_id("now").textContent = time[f].toFixed(2) + " s";', &
         '  }', &
         '  requestAnimationFrame(tick);', &
         '}', &
         'set_playing(playing); requestAnimationFrame(tick);', &
         'by_id("play").onclick = () => set_playing(!playing);', &
         'slider.oninput = () => { set_playing(false); go_to(Number(slider.value)); };', &
         'by_id("reset").onclick = () => { view = {...whole}; stale = true; };', &
         'window.addEventListener("resize", () => { stale = true; });', &
         'window.addEventListener("keydown", e => {', &
         '  if (e.key == " ") set_playing(!playing);', &
         '  else if (e.key == "ArrowRight") { set_playing(false); go_to(shown + 1); }', &
         '  else if (e.key == "ArrowLeft") { set_playing(false); go_to(shown - 1); }', &
         '  else return;', &
         '  e.preventDefault();', &
         '});', &
         '', &
         '// ---- Zoom and move: the point under the mouse stays where it is', &
         'picture.addEventListener("wheel", e => {', &
         '  e.preventDefault();', &
         '  const g = layout(), x = g.x_at(e.offsetX), y = g.y_at(e.offsetY);', &
         '  const pixels = e.deltaY*(e.deltaMode == 1 ? 30 : e.deltaMode == 2 ? 300 : 1);', &
         '  const zoom = Math.max(0.5, Math.min(500, view.zoom*Math.exp(-0.002*pixels))), k = view.zoom/zoom;', &
         '  view = {x: x + (view.x - x)*k, y: y + (view.y - y)*k, zoom}; stale = true;', &
         '}, {passive: false});', &
         'let held = null;', &
         'picture.addEventListener("pointerdown", e => { held = [e.clientX, e.clientY]; picture.style.cursor = "grabbing"; });', &
         'window.addEventListener("pointermove", e => {', &
         '  if (!held) return;', &
         '  const s = layout().s;', &
         '  view.x -= (e.clientX - held[0])/s; view.y += (e.clientY - held[1])/s;', &
         '  held = [e.clientX, e.clientY]; stale = true;', &
         '});', &
         'window.addEventListener("pointerup", () => { held = null; picture.style.cursor = "grab"; });', &
         'let seeking = false;', &
         'function seek(e) {', &
         '  const t = (e.clientX - graph.getBoundingClientRect().left - g_left)/(graph.clientWidth - g_left - g_right)*t_end;', &
         '  let f = time.findIndex(v => v >= t); if (f < 0) f = n_last;', &
         '  go_to(f);', &
         '}', &
         'graph.addEventListener("pointerdown", e => { seeking = true; seek(e); });', &
         'window.addEventListener("pointermove", e => { if (seeking) seek(e); });', &
         'window.addEventListener("pointerup", () => { seeking = false; });', &
         '</script></body></html>'])
   end subroutine write_page_script

end module mod_mpm_film
