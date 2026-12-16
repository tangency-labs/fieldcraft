// Trunk's initializer for FieldCraft's app: a page docked in a host's frame tells the host how far
// the app's download is, so the host can say so while it waits (docs/docking-protocol.md in
// SolidCraft, Transport › Web: the page's loading note). It carries only the two byte counts.
const PROTOCOL = 2;

export default function () {
  const docked = window.parent !== window;
  return {
    onProgress({ current, total }) {
      if (!docked) return;
      const loading = total > 0 ? { done: current, total } : { done: current };
      window.parent.postMessage({ craftDock: PROTOCOL, loading }, "*");
    },
  };
}
