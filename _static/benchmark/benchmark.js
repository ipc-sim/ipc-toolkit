// Synced playback for the Rigid IPC comparison page, written by
// benchmark/compare.py. Each scene's two viewers play in lockstep, share one
// camera, and share a timeline.
(() => {

function tightenDepth(mv){
  try {
    const fields = Object.getOwnPropertySymbols(mv).map(s => mv[s]);
    const controls = fields.find(f => f && typeof f.updateNearFar === 'function');
    const scene = fields.find(f => f && typeof f.farRadius === 'function');
    if(!controls || !scene || controls.tightDepth) return;
    const update = controls.updateNearFar.bind(controls);
    controls.updateNearFar = (near, far) => {
      update(near, far);
      // far is twice the larger of the camera distance and the scene's
      // radius, so this is the camera's clearance from the scene.
      const clearance = far / 2 - scene.farRadius();
      if(clearance > 0){
        controls.camera.near = Math.max(controls.camera.near, clearance / 2);
        controls.camera.updateProjectionMatrix();
      }
    };
    controls.tightDepth = true;
    // model-viewer only reframes on some camera moves, so a zoom could leave
    // a near plane that now cuts into the scene. We redo its own far-plane
    // rule (twice the larger of the orbit radius and the scene's radius) on
    // every camera change, which keeps the near plane in step.
    const reframe = () => {
      controls.updateNearFar(0, 2 * Math.max(scene.farRadius(), mv.getCameraOrbit().radius));
      if(typeof scene.queueRender === 'function') scene.queueRender();
    };
    mv.addEventListener('camera-change', reframe);
    reframe();
  } catch(e) {}
}
// The controls and scene exist as soon as the element upgrades, and
// model-viewer reframes through updateNearFar after every load, so wrapping
// it then covers everything that follows without waiting on a load event.
if(window.customElements) customElements.whenDefined('model-viewer').then(() =>
  document.querySelectorAll('model-viewer').forEach(tightenDepth));

function orderGlass(mv){
  const apply = () => {
    try {
      const scene = Object.getOwnPropertySymbols(mv).map(s => mv[s])
        .find(f => f && typeof f.farRadius === 'function');
      if(!scene) return;
      scene.traverse(o => {
        if(o.isMesh && o.material && o.material.name === 'glass-inner') o.renderOrder = -1;
      });
      if(typeof scene.queueRender === 'function') scene.queueRender();
    } catch(e) {}
  };
  mv.addEventListener('load', apply);
  if(mv.loaded) apply();
}
if(window.customElements) customElements.whenDefined('model-viewer').then(() =>
  document.querySelectorAll('model-viewer').forEach(orderGlass));

// A hand-picked view (VIEWS in compare.py) is framed for a viewer
// data-fit-aspect times as wide as it is tall. model-viewer holds the
// vertical field of view fixed, so a narrower viewer, like the docs page's
// half-column, would crop the view's sides. Instead we back the camera off
// in proportion, so the framed width still fits. Wider viewers keep the
// view as picked. We rewrite camera-orbit itself, which the reset button
// returns to.
function fitView(v){
  if(!v.clientHeight) return;
  v.dataset.fitOrbit = v.dataset.fitOrbit || v.getAttribute('camera-orbit');
  const [theta, phi, radius] = v.dataset.fitOrbit.split(' ');
  const k = Math.max(1, v.dataset.fitAspect / (v.clientWidth / v.clientHeight));
  const orbit = `${theta} ${phi} ${(parseFloat(radius) * k).toFixed(5)}m`;
  if(orbit !== v.getAttribute('camera-orbit')) v.setAttribute('camera-orbit', orbit);
}
document.querySelectorAll('model-viewer[data-fit-aspect]').forEach(v =>
  new ResizeObserver(() => fitView(v)).observe(v));

function homeCam(v){
  return {orbit: v.getAttribute('camera-orbit') || '0deg 75deg 105%',
          target: v.getAttribute('camera-target') || 'auto auto auto',
          fov: v.getAttribute('field-of-view') || 'auto'};
}
// Where a viewer's camera is heading: the orbit, target and field of view it
// eases toward. model-viewer reports a drag as the camera starts to move and
// stops reporting it as the user's once the pointer lifts, while the camera
// keeps easing. Copying the camera's current state would leave a partner
// short of the final view, so we read model-viewer's goals instead, from
// the controls and scene we find among its fields. If a future version
// renames them, we fall back to the current state.
function camGoal(v){
  const fields = Object.getOwnPropertySymbols(v).map(s => v[s]);
  const c = fields.find(f => f && f.goalSpherical && 'goalLogFov' in f);
  const scene = fields.find(f => f && typeof f.getTarget === 'function'
                                   && typeof f.farRadius === 'function');
  if(c && scene){
    const g = c.goalSpherical;
    return {o: {theta: g.theta, phi: g.phi, radius: g.radius}, t: scene.getTarget(),
            fov: Math.exp(c.goalLogFov)};
  }
  return {o: v.getCameraOrbit(), t: v.getCameraTarget(), fov: v.getFieldOfView()};
}
function resetCams(vs){
  vs.forEach(v => {
    for(const [k, home] of [['cameraOrbit', v.home.orbit],
                            ['cameraTarget', v.home.target],
                            ['fieldOfView', v.home.fov]]){
      v[k] = '';
      v[k] = home;
    }
    try { v.jumpCameraToGoal(); } catch(e) {}
  });
}

function tuneAO(mv){
  const ssao = mv.querySelector('ssao-effect');
  if(!ssao || !ssao.effects) return;
  const effect = ssao.effects[0], m = effect.ssaoMaterial, reach = Number(mv.dataset.ao);
  effect.luminanceInfluence = 0;
  effect.radius = 0.12;
  effect.samples = 32;
  m.bias = 0.0005;
  m.fade = 0.002;
  // model-viewer keeps its camera on its controls, which we find the way
  // TIGHT_DEPTH_JS does.
  const fields = Object.getOwnPropertySymbols(mv).map(s => mv[s]);
  const camera = fields.find(f => f && typeof f.updateNearFar === 'function')?.camera;
  if(!camera) return;
  const sync = () => {
    m.copyCameraSettings(camera);
    const range = camera.far - camera.near;
    m.proximityThreshold = reach / range;
    m.proximityFalloff = reach / 2 / range;
    ssao.effectComposer?.queueRender?.();
  };
  sync();
  requestAnimationFrame(sync);
  // TIGHT_DEPTH_JS listened first, so the planes have already moved when
  // this runs. model-viewer may still adjust them before drawing, so we
  // sync again on the next frame.
  mv.addEventListener('camera-change', () => { sync(); requestAnimationFrame(sync); });
}
// The effect builds its pass only once model-viewer-effects has loaded and
// the effect composer has attached to its viewer, which can happen after
// the viewer's own load. So we wait for both, then retry each frame until
// the pass exists.
if(window.customElements) customElements.whenDefined('ssao-effect').then(() =>
  document.querySelectorAll('model-viewer[data-ao]').forEach(mv => {
    const tune = () => mv.querySelector('ssao-effect')?.effects?.length
      ? tuneAO(mv) : requestAnimationFrame(tune);
    if(mv.loaded) tune(); else mv.addEventListener('load', tune, {once: true});
  }));

const PLAY = '<svg viewBox="0 0 16 16" width="14" height="14" aria-hidden="true"><path d="M4 2.5v11l9-5.5z" fill="currentColor"/></svg>', PAUSE = '<svg viewBox="0 0 16 16" width="14" height="14" aria-hidden="true"><path d="M4 2.5h3v11H4zM9 2.5h3v11H9z" fill="currentColor"/></svg>';
const pairs = {};
document.querySelectorAll('.rigid-ipc-scene model-viewer').forEach(v => {
  const i = v.dataset.pair;
  (pairs[i] ||= {a: null, b: null, dur: 0}).playing = true;
  pairs[i][v.dataset.side] = v;
});

// Rotating OR panning one viewer drives its partner (orbit + target + fov).
function linkCam(src, dst){
  if(!src || !dst) return;
  // We copy where the camera is heading (see camGoal) rather than where it
  // is, once a frame at most, on the frame after the change. Only the user's
  // own moves count: the partner's camera, which we set from code, reports
  // its changes as not the user's, so it can't echo them back.
  let queued = false;
  src.addEventListener('camera-change', e => {
    if(queued || (e.detail && e.detail.source !== 'user-interaction')) return;
    queued = true;
    requestAnimationFrame(() => {
      queued = false;
      const {o, t, fov} = camGoal(src);
      // A camera caught mid-load can report NaN, and passing that on would
      // leave the partner with no view at all, so we skip such a frame.
      if(![o.theta, o.phi, o.radius, t.x, t.y, t.z, fov].every(Number.isFinite)) return;
      dst.cameraOrbit  = o.theta + 'rad ' + o.phi + 'rad ' + o.radius + 'm';
      dst.cameraTarget = t.x + 'm ' + t.y + 'm ' + t.z + 'm';
      dst.fieldOfView  = fov + 'deg';
    });
  });
}

const fmtT = (t, d) => t.toFixed(2) + ' / ' + d.toFixed(2) + ' s';
const viewers = p => [p.a, p.b].filter(Boolean);

for(const [i, p] of Object.entries(pairs)){
  p.slider = document.querySelector('.rigid-ipc-scrub[data-pair="' + i + '"]');
  p.btn    = document.querySelector('.rigid-ipc-play[data-pair="' + i + '"]');
  p.label  = document.querySelector('.rigid-ipc-time[data-pair="' + i + '"]');
  linkCam(p.a, p.b); linkCam(p.b, p.a);
  viewers(p).forEach(v => { v.home = homeCam(v); });
  document.querySelectorAll('.rigid-ipc-reset[data-pair="' + i + '"]')
    .forEach(b => { b.onclick = () => resetCams(viewers(p)); });
  p.setPlaying = on => {
    p.playing = on;
    p.btn.innerHTML = on ? PAUSE : PLAY;
    p.btn.setAttribute('aria-label', on ? 'Pause' : 'Play');
    viewers(p).forEach(v => { try { on ? v.play() : v.pause(); } catch(e){} });
  };
  p.btn.onclick = () => p.setPlaying(!p.playing);
  p.slider.oninput = () => {
    p.setPlaying(false);
    const t = +p.slider.value;
    viewers(p).forEach(v => { try { v.currentTime = t; } catch(e){} });
    p.label.textContent = fmtT(t, p.dur);
  };
}

// Only viewers on screen drive their partner and timeline each frame.
const visible = new Set();
const io = new IntersectionObserver(es => es.forEach(e =>
  e.isIntersecting ? visible.add(e.target) : visible.delete(e.target)),
  {rootMargin: '150px'});
Object.values(pairs).forEach(p => { if(p.a) io.observe(p.a); });

function loop(){
  for(const p of Object.values(pairs)){
    if(p.dur === 0 && p.a && p.a.duration > 0){
      p.dur = p.a.duration;
      p.slider.max = p.dur;
      p.slider.step = Math.max(p.dur / 500, 1e-4);
    }
    if(p.a && visible.has(p.a) && p.dur > 0){
      const t = p.a.currentTime || 0;
      if(p.playing && p.b){ try { p.b.currentTime = t; } catch(e){} }
      p.slider.value = t;
      p.label.textContent = fmtT(t, p.dur);
    }
  }
  requestAnimationFrame(loop);
}
requestAnimationFrame(loop);

const playAll = document.getElementById('rigid-ipc-play-all');
if(playAll) playAll.onclick = () => {
  const on = Object.values(pairs).some(p => !p.playing);
  Object.values(pairs).forEach(p => p.setPlaying(on));
};
const restartAll = document.getElementById('rigid-ipc-restart-all');
if(restartAll) restartAll.onclick = () => Object.values(pairs).forEach(p =>
  viewers(p).forEach(v => { try { v.currentTime = 0; } catch(e){} }));
const jump = document.getElementById('rigid-ipc-jump');
if(jump) jump.onchange = () => {
  if(jump.value) location.hash = jump.value;
  jump.value = '';
};

// The charts' data lives in plots.js, which keeps it out of the page. We draw
// each chart into its placeholder before anything below resizes or recolors it.
const plots = window.RIGID_IPC_PLOTS;
if(plots && window.Plotly) document.querySelectorAll('.rigid-ipc-chart').forEach(gd => {
  const p = plots.figures[gd.id];
  if(p) Plotly.newPlot(gd, p.data,
    {...p.layout, template: plots.templates[p.template]}, plots.config);
});

// A grouped test's plots start folded away. Plotly can't measure a closed
// details element, so we resize its charts when it opens, and open the test
// that a link lands on. Sphinx puts every test's label on the shared section,
// so we find the test by its data-anchor instead of its id.
document.querySelectorAll('details.rigid-ipc-test').forEach(d =>
  d.addEventListener('toggle', () => {
    if(d.open && window.Plotly) d.querySelectorAll('.js-plotly-plot')
      .forEach(gd => Plotly.Plots.resize(gd));
  }));
const openTest = () => {
  const id = decodeURIComponent(location.hash.slice(1));
  const d = [...document.querySelectorAll('details.rigid-ipc-test')]
    .find(d => d.dataset.anchor === id);
  if(d){ d.open = true; d.scrollIntoView(); }
};
addEventListener('hashchange', openTest);
openTest();

// Material switches palettes by setting data-md-color-scheme on <body>. The
// CSS follows it on its own, but Plotly bakes colors into its SVG, so we
// relayout each chart when the scheme changes. Charts have transparent
// backgrounds, so only ink, rules, the grey sub-labels and the series colors
// change.
const DARK = {font: '#d5d7e0', grid: 'rgba(255,255,255,0.12)', line: 'rgba(255,255,255,0.35)'};
const SWAP = {'#2E7D32': '#66bb6a', '#444': '#b0b0ab', 'crimson': '#ff6b81',
              '#6b6b6b': '#a0a3b1', '#ef543a': '#ef543a',
              '#7e56c2': '#9574cd'};
// Bars carry their color on the marker and lines on the line.
const traceKey = t => t.type === 'bar' ? 'marker.color' : 'line.color';
const swapSub = t => t && t.replaceAll('#6b6b6b', '#a0a3b1');
const isDark = () => document.body.getAttribute('data-md-color-scheme') === 'slate';

function themePlot(gd, dark){
  const L = gd.layout;
  if(!L || !window.Plotly) return;
  const axes = Object.keys(L).filter(k => /^[xy]axis\d*$/.test(k));
  // Snapshot the light colors once, so switching back restores them exactly.
  if(!gd._light){
    const o = {'font.color': L.font?.color ?? null,
               'title.text': L.title?.text ?? null};
    for(const k of axes){
      for(const p of ['gridcolor', 'linecolor', 'tickcolor'])
        o[k + '.' + p] = L[k][p] ?? null;
      if(L[k].ticktext) o[k + '.ticktext'] = [...L[k].ticktext];
    }
    (L.annotations || []).forEach((a, i) =>
      o['annotations[' + i + '].font.color'] = a.font?.color ?? null);
    gd._light = o;
    gd._lightTraces = gd.data.map(t => traceKey(t) === 'marker.color'
      ? t.marker?.color : t.line?.color);
  }
  const upd = {...gd._light};
  if(dark){
    upd['font.color'] = DARK.font;
    upd['title.text'] = swapSub(upd['title.text']);
    for(const k of axes){
      upd[k + '.gridcolor'] = DARK.grid;
      upd[k + '.linecolor'] = upd[k + '.tickcolor'] = DARK.line;
      if(upd[k + '.ticktext']) upd[k + '.ticktext'] = upd[k + '.ticktext'].map(swapSub);
    }
    for(const k of Object.keys(upd))
      if(k.startsWith('annotations[')) upd[k] = SWAP[upd[k]] || upd[k];
  }
  // Group the traces by where they keep their color, so each chart takes one
  // Plotly.update (and one redraw) instead of one restyle per trace.
  const groups = {};
  gd.data.forEach((t, i) => {
    const c = gd._lightTraces[i];
    (groups[traceKey(t)] ??= {idx: [], colors: []});
    groups[traceKey(t)].idx.push(i);
    groups[traceKey(t)].colors.push(dark ? SWAP[c] || c : c);
  });
  const [first, ...rest] = Object.entries(groups);
  rest.forEach(([k, g]) => Plotly.restyle(gd, {[k]: g.colors}, g.idx));
  if(first) Plotly.update(gd, {[first[0]]: first[1].colors}, upd, first[1].idx);
  else Plotly.relayout(gd, upd);
}
const themeAll = () => document.querySelectorAll('.js-plotly-plot')
  .forEach(gd => themePlot(gd, isDark()));
new MutationObserver(themeAll).observe(document.body,
  {attributes: true, attributeFilter: ['data-md-color-scheme']});
themeAll();
})();
