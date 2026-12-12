(() => {
  const dialog = document.querySelector('#sky-map-dialog');
  if (typeof dialog.showModal !== 'function') return;

  let trigger;
  for (const link of document.querySelectorAll('[data-sky-map]')) {
    link.setAttribute('aria-haspopup', 'dialog');
    link.addEventListener('click', event => {
      if (event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      event.preventDefault();
      trigger = link;
      dialog.showModal();
    });
  }

  dialog.addEventListener('click', event => {
    if (event.target === dialog) dialog.close();
  });
  dialog.addEventListener('close', () => trigger?.focus({ preventScroll: true }));
})();
