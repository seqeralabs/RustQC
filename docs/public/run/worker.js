// One run per worker: the page terminates it afterwards, which frees the
// wasm memory and gives the next run a fresh thread pool.
import init, { initThreadPool, register_input, run, take_outputs } from './pkg/rustqc.js';

self.onmessage = async ({ data: { files, args, channel, threads } }) => {
  try {
    const wasm = await init();
    await initThreadPool(threads);
    for (const file of files) {
      register_input(file.name, URL.createObjectURL(file), file.size);
    }
    const code = run(args, channel);
    const outputs = take_outputs();
    // Wasm memory only grows, so its final size is the run's peak.
    const peakBytes = wasm.memory.buffer.byteLength;
    self.postMessage({ code, outputs, peakBytes }, outputs.map(([, bytes]) => bytes.buffer));
  } catch (e) {
    self.postMessage({ code: 1, outputs: [], error: String((e && e.stack) || e) });
  }
};
