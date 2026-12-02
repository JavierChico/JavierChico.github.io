(() => {
  const root = document.documentElement;
  const button = document.querySelector('.theme-toggle');
  const saved = (() => { try { return localStorage.getItem('theme'); } catch { return null; } })();
  if (saved === 'light' || saved === 'dark') root.dataset.theme = saved;
  const updateButton = () => {
    const dark = root.dataset.theme ? root.dataset.theme === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches;
    button?.setAttribute('aria-label', `Switch to ${dark ? 'light' : 'dark'} theme`);
  };
  updateButton();
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', updateButton);
  button?.addEventListener('click', () => {
    const dark = root.dataset.theme ? root.dataset.theme === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches;
    root.dataset.theme = dark ? 'light' : 'dark';
    try { localStorage.setItem('theme', root.dataset.theme); } catch {}
    updateButton();
  });
  // Group markers retain their anchor links as a no-JavaScript fallback.
  const map = document.querySelector('.world-map');
  if (map) {
    let activePin = null;
    const closePanel = (restoreFocus = false) => {
      if (!activePin) return;
      const pin = activePin;
      document.getElementById(pin.dataset.mapPanel).hidden = true;
      pin.setAttribute('aria-expanded', 'false');
      activePin = null;
      if (restoreFocus) pin.focus();
    };
    map.querySelectorAll('[data-map-panel]').forEach(pin => {
      // Keep real anchor destinations when JavaScript is unavailable.
      pin.setAttribute('role', 'button');
      pin.addEventListener('keydown', event => {
        if (event.key === ' ') { event.preventDefault(); pin.click(); }
      });
      pin.addEventListener('click', event => {
      event.preventDefault();
      if (activePin === pin) { closePanel(true); return; }
      closePanel();
      const panel = document.getElementById(pin.dataset.mapPanel);
      activePin = pin;
      panel.hidden = false;
      pin.setAttribute('aria-expanded', 'true');
      panel.querySelector('.map-panel-close').focus();
      });
    });
    map.addEventListener('focusout', event => {
      if (!activePin) return;
      const panel = document.getElementById(activePin.dataset.mapPanel);
      if (event.relatedTarget && event.relatedTarget !== activePin && !panel.contains(event.relatedTarget)) closePanel();
    });
    map.querySelectorAll('.map-panel-close').forEach(button => button.addEventListener('click', () => closePanel(true)));
    document.addEventListener('keydown', event => {
      if (event.key === 'Escape' && activePin) closePanel(true);
    });
    document.addEventListener('click', event => {
      if (activePin && !event.target.closest('.map-panel') && !event.target.closest('[data-map-panel]')) closePanel();
    });
  }
  document.querySelectorAll('[data-year]').forEach(el => el.textContent = new Date().getFullYear());
  document.querySelectorAll('.video-launch').forEach(button => button.addEventListener('click', () => {
    const container = button.closest('.video');
    const iframe = document.createElement('iframe');
    iframe.src = `https://www.youtube-nocookie.com/embed/${container.dataset.video}?autoplay=1`;
    iframe.title = `${button.getAttribute('aria-label').replace(/^Play /i, '')} (YouTube video)`;
    iframe.allow = 'accelerometer; autoplay; clipboard-write; encrypted-media; gyroscope; picture-in-picture; web-share';
    iframe.allowFullscreen = true;
    iframe.tabIndex = 0;
    container.replaceChildren(iframe);
    container.classList.add('playing');
    iframe.focus();
  }));
})();
