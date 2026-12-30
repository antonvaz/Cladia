// What the canvas viewers (treeview.js, graphview.js, seqview.js) share.

// Sizes a canvas to width x height page pixels, sharp on high-density screens
function sizeCanvas(canvas, width, height) {
  const dpr = window.devicePixelRatio || 1;
  canvas.width = Math.round(width * dpr);
  canvas.height = Math.round(height * dpr);
  canvas.style.width = `${width}px`;
  canvas.style.height = `${height}px`;
  canvas.getContext("2d").setTransform(dpr, 0, 0, dpr, 0, 0);
  return dpr;
}

// The keys a wheel event counts with. Smooth-scrolling mice keep sending wheel
// events after the wheel was let go; a key released meanwhile must not turn the
// rest of that scroll into another action (a zoom into a pan). So within one
// continuous scroll (gaps under WHEEL_STREAK ms) released keys still count;
// keys pressed take effect at once.
const WHEEL_STREAK = 150;
let lastWheel = { at: 0, ctrl: false, shift: false };
function wheelKeys(e) {
  const keys = { ctrl: e.ctrlKey, shift: e.shiftKey };
  if (e.timeStamp - lastWheel.at < WHEEL_STREAK && !keys.ctrl && !keys.shift) {
    keys.ctrl = lastWheel.ctrl;
    keys.shift = lastWheel.shift;
  }
  lastWheel = { at: e.timeStamp, ...keys };
  return keys;
}
