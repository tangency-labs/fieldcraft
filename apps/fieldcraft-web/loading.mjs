// Trunk's initializer for FieldCraft's app (SolidCraft's docs/docking-protocol.md, Transport › Web).
//
// A page docked in a host's frame tells the host how far the app's download is, so the host can
// say so while it waits: it carries only the two byte counts.
//
// A page a session moves to (its window or frame named "craft-dock-move" by the host) takes the
// app compiled already from the page the session leaves, through the host: it asks the host before
// it loads, and starts the app from that module when it is the one its own page names. Trunk's
// loader then finds the app started and fetches nothing.
const PROTOCOL = 2;
const MOVE_TARGET = "craft-dock-move";
// The element naming the app's file; the page leaving names its own the same way (craft-dock's
// `APP_FILE`), and a module from another file is not this page's.
const APP_FILE = 'link[rel="preload"][as="fetch"][type="application/wasm"]';
// The app's JavaScript bindings, which Trunk's loader imports too: one module, started once.
const BINDINGS = 'link[rel="modulepreload"][href$=".js"]';

const framed = window.parent !== window;
const host = framed ? window.parent : window.opener;

// The module the page a session leaves hands this page, or null when the host has none for it or
// it is another file's.
async function handed() {
  const port = await new Promise((resolve) => {
    function answered(event) {
      if (event.source !== host || event.data?.craftDock !== PROTOCOL || typeof event.data.compiled !== "string") return;
      removeEventListener("message", answered);
      resolve(event.data.compiled === "port" ? (event.ports[0] ?? null) : null);
    }
    addEventListener("message", answered);
    host.postMessage({ craftDock: PROTOCOL, compiled: "ask" }, "*");
  });
  if (port === null) return null;
  const own = document.querySelector(APP_FILE)?.getAttribute("href");
  return new Promise((resolve) => {
    port.onmessage = (event) => resolve(own && event.data?.wasm === own ? event.data.module : null);
    // The module cannot come into this page (another agent cluster): it loads its own.
    port.onmessageerror = () => resolve(null);
  });
}

let module = null;
if (window.name === MOVE_TARGET && host) {
  const started = performance.now();
  module = await handed();
  if (module) {
    const bindings = await import(document.querySelector(BINDINGS).href);
    await bindings.default({ module_or_path: module });
    console.info(`dock: the app came compiled from the page the session left; started in ${Math.round(performance.now() - started)} ms`);
  }
}

export default function () {
  // Started already: Trunk's loader finds it so and loads nothing.
  if (module) return undefined;
  const started = performance.now();
  return {
    onProgress({ current, total }) {
      if (!framed) return;
      const loading = total > 0 ? { done: current, total } : { done: current };
      window.parent.postMessage({ craftDock: PROTOCOL, loading }, "*");
    },
    onSuccess() {
      console.info(`dock: the app was downloaded and compiled in ${Math.round(performance.now() - started)} ms`);
    },
  };
}
