import { afterEach, describe, expect, it, vi } from 'vitest';
import { PerspectiveCamera } from 'three';
import { captureScreenshot, getCaptureSize, startRecording } from '../../src/rendering/capture.js';

let offscreen;
vi.mock('three', async importOriginal => ({
  ...await importOriginal(),
  WebGLRenderer: class {
    constructor() { return offscreen; }
  },
}));

afterEach(() => vi.unstubAllGlobals());

function setup() {
  const scene = {}, camera = new PerspectiveCamera(18, 16 / 9);
  const uniforms = { uSizeScale: { value: 80 }, uMaxPointSize: { value: 32 } };
  const points = { material: { uniforms } };
  const track = { stop: vi.fn() };
  const stream = { getTracks: () => [track] };
  const gl = {
    MAX_RENDERBUFFER_SIZE: 0, MAX_TEXTURE_SIZE: 1, MAX_VIEWPORT_DIMS: 2, ALIASED_POINT_SIZE_RANGE: 3,
    getParameter: i => [4096, 4096, Int32Array.of(2048, 3072), Float32Array.of(1, 256)][i],
  };
  const renderer = {
    getContext: () => gl,
    domElement: { captureStream: () => stream },
    getSize: vector => vector.set(640, 360),
    getPixelRatio: () => 1.5,
    getViewport: vector => vector.set(0, 0, 640, 360),
    getScissorTest: () => true,
    setDrawingBufferSize: vi.fn(), setViewport: vi.fn(), setScissorTest: vi.fn(),
    render: vi.fn(), dispose: vi.fn(),
  };
  offscreen = renderer;
  const output = {
    captureStream: () => stream,
    getContext: () => ({ canvas: output, drawImage: vi.fn() }),
    toBlob: callback => callback(new Blob(['png'], { type: 'image/png' })),
  };
  vi.stubGlobal('document', { createElement: () => output });
  const recorder = { start: vi.fn(), stop: vi.fn() };
  vi.stubGlobal('MediaRecorder', class {
    static isTypeSupported(type) { return type === 'video/mp4'; }
    constructor() { return recorder; }
  });
  const options = { scene, camera, points, renderer, width: 1920, height: 1080 };
  return { options, output, renderer, recorder, track, uniforms };
}

describe('capture size', () => {
  it('fits the long edge in portrait and landscape and rounds movie sizes to even pixels', () => {
    expect(getCaptureSize({ clientWidth: 390, clientHeight: 644 }, 3840)).toEqual({ width: 2325, height: 3840 });
    expect(getCaptureSize({ clientWidth: 644, clientHeight: 390 }, 1920, { video: true })).toEqual({ width: 1920, height: 1162 });
    expect(getCaptureSize({ clientWidth: 0, clientHeight: 480 }, 1920)).toEqual({ width: 1920, height: 1080 });
  });

  it('respects typed GPU limits and restores the live frame after rendering a still', async () => {
    const { renderer, options, uniforms, output } = setup();
    renderer.render.mockImplementationOnce(() => expect(uniforms.uMaxPointSize.value).toBe(256));
    const blob = await captureScreenshot({ ...options, width: 3840, height: 2160 });
    expect(blob.type).toBe('image/png');
    expect([output.width, output.height]).toEqual([2048, 1152]);
    expect(renderer.setDrawingBufferSize.mock.calls).toEqual([[2048, 1152, 1], [640, 360, 1.5]]);
    expect(renderer.setScissorTest.mock.calls).toEqual([[false], [true]]);
    expect(renderer.render).toHaveBeenLastCalledWith(options.scene, options.camera);
    expect(uniforms.uMaxPointSize.value).toBe(32);
    expect(uniforms.uSizeScale.value).toBe(80);
  });

  it('restores point uniforms and the screen even if drawing fails', async () => {
    const { renderer, options, uniforms } = setup();
    renderer.render.mockImplementationOnce(() => { throw new Error('draw failed'); });
    await expect(captureScreenshot(options)).rejects.toThrow('draw failed');
    expect(renderer.render).toHaveBeenLastCalledWith(options.scene, options.camera);
    expect(uniforms.uMaxPointSize.value).toBe(32);
  });
});

describe('video recording', () => {
  it('falls back to MP4 and waits for the final frame once, even after two stop requests', async () => {
    const { options, renderer, recorder, track } = setup();
    const session = startRecording({ ...options, ssaa: 2 });
    options.camera.fov = 34;
    session.renderFrame(options.scene, options.camera);
    expect(renderer.render.mock.calls[0][1].fov).toBe(18);
    expect(renderer.setDrawingBufferSize).toHaveBeenCalledWith(2048, 1152, 1);
    expect(session.stop()).toBe(session.done);
    expect(session.stop()).toBe(session.done);
    expect(recorder.stop).toHaveBeenCalledOnce();
    session.renderFrame(options.scene, options.camera);
    expect(renderer.render).toHaveBeenCalledOnce();
    recorder.ondataavailable({ data: new Blob(['movie']) });
    recorder.onstop();
    const blob = await session.done;
    expect(blob.type).toBe('video/mp4');
    expect(blob.size).toBe(5);
    expect(track.stop).toHaveBeenCalledOnce();
    expect(renderer.dispose).toHaveBeenCalledOnce();
  });

  it('cleans up on a codec error before anyone presses stop', async () => {
    const { options, renderer, recorder, track } = setup();
    const session = startRecording(options);
    recorder.onerror({ error: new Error('encoder failed') });
    await expect(session.done).rejects.toThrow('encoder failed');
    session.stop();
    expect(recorder.stop).not.toHaveBeenCalled();
    expect(track.stop).toHaveBeenCalledOnce();
    expect(renderer.dispose).toHaveBeenCalledOnce();
  });

  it('reports a failed recording render without interrupting simulation playback', async () => {
    const { options, renderer, track } = setup();
    const session = startRecording(options);
    renderer.render.mockImplementation(() => { throw new Error('context lost'); });
    session.renderFrame(options.scene, options.camera);
    await expect(session.done).rejects.toThrow('context lost');
    expect(track.stop).toHaveBeenCalledOnce();
    expect(renderer.dispose).toHaveBeenCalledOnce();
  });

  it('rejects a recording without any frames', async () => {
    const { options, recorder } = setup();
    const session = startRecording(options);
    session.stop();
    recorder.onstop();
    await expect(session.done).rejects.toThrow('No video frames');
  });
});
