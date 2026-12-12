import * as THREE from 'three';

// Limit the long edge in either orientation. Video codecs often require
// even dimensions, including when the stage has an odd CSS pixel size.
export function getCaptureSize(viewport, longEdge, { video = false } = {}) {
  let w = viewport?.clientWidth, h = viewport?.clientHeight;
  if (!(w > 0 && h > 0)) [w, h] = [16, 9];
  const unit = video ? 2 : 1;
  const scale = longEdge / Math.max(w, h);
  const pixels = side => unit * Math.max(1, Math.round(side * scale / unit));
  return { width: pixels(w), height: pixels(h) };
}

// Apply both the device limits and the supersampling budget before
// allocating a framebuffer. WebGL returns typed arrays for the two ranges.
function bufferSize(renderer, width, height, dpr, ssaa) {
  const gl = renderer.getContext();
  const limit = Math.min(gl.getParameter(gl.MAX_RENDERBUFFER_SIZE), gl.getParameter(gl.MAX_TEXTURE_SIZE));
  const [maxWidth, maxHeight] = gl.getParameter(gl.MAX_VIEWPORT_DIMS);
  const scale = Math.min(
    dpr * Math.max(1, Math.floor(ssaa)),
    Math.min(limit, maxWidth) / width,
    Math.min(limit, maxHeight) / height,
    Math.sqrt(16_000_000 / (width * height))
  );
  return {
    w: Math.max(1, Math.floor(width * scale)),
    h: Math.max(1, Math.floor(height * scale)),
    maxPointSize: gl.getParameter(gl.ALIASED_POINT_SIZE_RANGE)?.[1] ?? 64,
  };
}

function syncCamera(src, dst, width, height, fov) {
  dst.copy(src, false);
  dst.aspect = width / height;
  dst.fov = fov;
  dst.clearViewOffset();
  dst.updateProjectionMatrix();
  dst.updateMatrixWorld(true);
}

function renderFrame(renderer, scene, camera, points, { h, maxPointSize }) {
  const { uSizeScale, uMaxPointSize } = points?.material?.uniforms ?? {};
  const prevScale = uSizeScale?.value, prevMax = uMaxPointSize?.value;
  try {
    if (uSizeScale) uSizeScale.value = 0.5 * h / Math.tan(camera.fov * Math.PI / 360);
    if (uMaxPointSize) uMaxPointSize.value = maxPointSize;
    renderer.render(scene, camera);
  } finally {
    if (uSizeScale) uSizeScale.value = prevScale;
    if (uMaxPointSize) uMaxPointSize.value = prevMax;
  }
}

function outputContext(width, height) {
  const canvas = document.createElement('canvas');
  canvas.width = width;
  canvas.height = height;
  const ctx = canvas.getContext('2d');
  if (!ctx) throw new Error('Could not allocate the export canvas');
  ctx.imageSmoothingEnabled = true;
  ctx.imageSmoothingQuality = 'high';
  return ctx;
}

export function saveCapture(blob) {
  const ts = new Date();
  const pad = n => String(n).padStart(2, '0');
  const date = `${ts.getFullYear()}${pad(ts.getMonth() + 1)}${pad(ts.getDate())}`;
  const time = `${pad(ts.getHours())}${pad(ts.getMinutes())}${pad(ts.getSeconds())}`;
  const video = blob.type.startsWith('video/');
  const suffix = video ? (blob.type.startsWith('video/mp4') ? 'mp4' : 'webm') : 'png';
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.href = url;
  link.download = `quantum_${video ? 'recording' : 'screenshot'}_${date}_${time}.${suffix}`;
  document.body.appendChild(link);
  link.click();
  setTimeout(() => {
    URL.revokeObjectURL(url);
    link.remove();
  }, 0);
}

export async function captureScreenshot({ scene, camera, points, renderer, width, height, dpr = 1, ssaa = 1 }) {
  const clone = new THREE.PerspectiveCamera();
  syncCamera(camera, clone, width, height, camera.fov);
  const buffer = bufferSize(renderer, width, height, dpr, ssaa);
  const output = outputContext(Math.min(width, buffer.w), Math.min(height, buffer.h));

  // Use the live colour conversion and multisampling. Restore the renderer
  // synchronously so the next simulation step never sees the capture size.
  const size = renderer.getSize(new THREE.Vector2());
  const pixelRatio = renderer.getPixelRatio();
  const viewport = renderer.getViewport(new THREE.Vector4());
  const scissor = renderer.getScissorTest();
  try {
    renderer.setScissorTest(false);
    renderer.setDrawingBufferSize(buffer.w, buffer.h, 1);
    renderFrame(renderer, scene, clone, points, buffer);
    output.drawImage(renderer.domElement, 0, 0, output.canvas.width, output.canvas.height);
  } finally {
    renderer.setDrawingBufferSize(size.x, size.y, pixelRatio);
    renderer.setViewport(viewport);
    renderer.setScissorTest(scissor);
    renderer.render(scene, camera);
  }
  return new Promise((resolve, reject) => {
    output.canvas.toBlob(blob => {
      if (blob?.size) resolve(blob);
      else reject(new Error('PNG encoding failed'));
    }, 'image/png');
  });
}

export function startRecording({
  scene, camera, points, width, height, dpr = 1, fps = 60, ssaa = 1,
  mimeCandidates = ['video/webm;codecs=vp9', 'video/webm;codecs=vp8', 'video/webm', 'video/mp4'],
  videoBitsPerSecond = 25_000_000,
}) {
  if (!scene || !camera) throw new Error('Scene and camera are required');
  if (!globalThis.MediaRecorder) throw new Error('MediaRecorder is not available');
  const mimeType = mimeCandidates.find(type => MediaRecorder.isTypeSupported(type));
  if (!mimeType) throw new Error('No supported video format');

  const clone = new THREE.PerspectiveCamera();
  // Resizing the live stage mid-recording must not change the movie's framing.
  const fov = camera.fov;
  const offscreen = new THREE.WebGLRenderer({ antialias: true, alpha: false, powerPreference: 'high-performance' });
  offscreen.outputColorSpace = THREE.SRGBColorSpace;
  offscreen.toneMapping = THREE.NoToneMapping;
  const chunks = [];
  let stream, recorder, output, buffer;
  let stopping = false, finished = false;

  function release() {
    finished = true;
    if (recorder) recorder.onerror = recorder.ondataavailable = recorder.onstop = null;
    for (const track of stream?.getTracks() ?? []) track.stop();
    offscreen.dispose();
  }

  // One completion promise handles both the stop button and a codec
  // failure that arrives during recording, before anyone requests a stop.
  let fail;
  const done = new Promise((resolve, reject) => {
    fail = error => {
      if (finished) return;
      release();
      reject(error);
    };
    try {
      buffer = bufferSize(offscreen, width, height, dpr, ssaa);
      offscreen.setDrawingBufferSize(buffer.w, buffer.h, 1);
      if (buffer.w !== width || buffer.h !== height) output = outputContext(width, height);
      stream = (output?.canvas ?? offscreen.domElement).captureStream?.(fps);
      if (!stream) throw new Error('Canvas captureStream is not available');
      recorder = new MediaRecorder(stream, { mimeType, videoBitsPerSecond });
      recorder.ondataavailable = event => {
        if (event.data?.size) chunks.push(event.data);
      };
      recorder.onerror = event => fail(event.error ?? new Error('Video encoding failed'));
      recorder.onstop = () => {
        if (!stopping) return fail(new Error('Recording interrupted'));
        if (!chunks.length) return fail(new Error('No video frames were recorded'));
        try {
          const blob = new Blob(chunks, { type: mimeType });
          release();
          resolve(blob);
        } catch (error) {
          fail(error);
        }
      };
      recorder.start();
    } catch (error) {
      fail(error);
    }
  });

  return {
    done,
    mimeType,
    renderFrame(srcScene, srcCamera, srcPoints = points) {
      if (stopping || finished) return;
      try {
        syncCamera(srcCamera, clone, width, height, fov);
        renderFrame(offscreen, srcScene, clone, srcPoints, buffer);
        output?.drawImage(offscreen.domElement, 0, 0, width, height);
      } catch (error) {
        fail(error);
      }
    },
    stop() {
      if (!stopping && !finished) {
        stopping = true;
        try { recorder.stop(); } catch (error) { fail(error); }
      }
      return done;
    },
  };
}
