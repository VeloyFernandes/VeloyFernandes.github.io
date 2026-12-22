/* Header menu on small screens */
(function () {
  var menu = document.querySelector('.site-menu'), nav = document.getElementById('site-nav');
  if (!menu || !nav) return;
  function set(open) { nav.classList.toggle('open', open); menu.setAttribute('aria-expanded', open ? 'true' : 'false'); }
  menu.addEventListener('click', function () { set(!nav.classList.contains('open')); });
  nav.addEventListener('click', function (e) { if (e.target.tagName === 'A') set(false); });
  document.addEventListener('click', function (e) { if (!e.target.closest('.site-top')) set(false); });
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape' && nav.classList.contains('open')) { set(false); menu.focus(); } });
})();
