// The jobs worker (src/job_worker.rs): the app's own wasm, started in a dedicated worker.
//
// The page (src/jobs.rs) sends the app's wasm-bindgen script and its compiled wasm, or the wasm's
// URL where a browser can't send a compiled module. Both are the files the page itself runs, so
// nothing is downloaded or compiled twice. The app's `main` sees it runs in a worker and runs the
// page's job instead of starting the window. A start that fails is reported to the page as the
// worker's error.
//
// Structure follows SolidCraft's apps/solidcraft-web/compute-worker.js (MIT OR Apache-2.0).
const fail = (error) => setTimeout(() => { throw error; });
const appFile = (value, pattern) => {
  const url = new URL(String(value), self.location.href);
  const here = new URL("./", self.location.href).href;
  if (url.origin !== self.location.origin || !url.href.startsWith(here) || !pattern.test(url.href.slice(here.length))) {
    throw new Error("the jobs worker was sent a file that isn't the app's");
  }
  return url.href;
};
self.addEventListener(
  "message",
  async (event) => {
    try {
      const { glue, wasm, module } = event.data || {};
      const script = appFile(glue, /^fieldcraft-web(?:-[0-9a-f]+)?\.js$/);
      const compiled = module instanceof WebAssembly.Module ? module : appFile(wasm, /^fieldcraft-web(?:-[0-9a-f]+)?_bg\.wasm$/);
      const { default: init } = await import(script);
      await init({ module_or_path: compiled });
    } catch (error) {
      fail(error);
    }
  },
  { once: true },
);
