(() => {
  const image = document.querySelector('#source-820-illustration');
  const control = document.querySelector('.source-animation-control');
  const status = document.querySelector('#source-820-animation-status');
  const poster = image.getAttribute('src');

  function stop() {
    image.src = poster;
    control.textContent = 'Play animation';
  }

  control.addEventListener('click', () => {
    status.textContent = '';
    if (image.getAttribute('src') === poster) {
      image.src = image.dataset.animationSrc;
      control.textContent = 'Stop animation';
    } else {
      stop();
    }
  });

  image.addEventListener('error', () => {
    if (image.getAttribute('src') === image.dataset.animationSrc) {
      stop();
      status.textContent = 'Animation unavailable.';
    }
  });

  control.hidden = false;
})();
