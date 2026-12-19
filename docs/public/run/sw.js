// RustQC's threads need a cross-origin isolated page, which takes response
// headers that GitHub Pages cannot send. This worker adds them to everything
// the run page loads; it is registered with that page as its scope.
self.addEventListener('install', () => self.skipWaiting());
self.addEventListener('activate', (event) => event.waitUntil(self.clients.claim()));

self.addEventListener('fetch', (event) => {
  const { request } = event;
  // Chrome rejects this combination when fetched from a worker.
  if (request.cache === 'only-if-cached' && request.mode !== 'same-origin') return;
  event.respondWith(
    fetch(request).then((response) => {
      if (response.status === 0) return response;
      const headers = new Headers(response.headers);
      headers.set('Cross-Origin-Opener-Policy', 'same-origin');
      // require-corp, not credentialless: Safari supports only require-corp.
      // The page's own files are same-origin, and its one cross-origin
      // request, the example download, is a CORS fetch, which this allows.
      headers.set('Cross-Origin-Embedder-Policy', 'require-corp');
      return new Response(response.body, {
        status: response.status,
        statusText: response.statusText,
        headers,
      });
    }),
  );
});
