// Classic script shared by the analysis and phenotype pages.
// A click can target the common ancestor of its pointerdown/pointerup
// targets. In a modal that may be the backdrop even when the reviewer
// started selecting text in the card. Only genuine backdrop taps dismiss.
(function () {
  "use strict";

  const MOVE_LIMIT = 5; // CSS pixels; tolerate normal click/tap jitter.
  let gesture = null;
  let releasedTarget = null;
  let eligibleClick = null;

  function reset() {
    gesture = null;
    releasedTarget = null;
    eligibleClick = null;
  }

  function moved(event) {
    return Math.hypot(event.clientX - gesture.x, event.clientY - gesture.y) > MOVE_LIMIT;
  }

  document.addEventListener("pointerdown", (event) => {
    reset();
    if (event.button !== 0 || event.isPrimary === false) return;
    gesture = {
      id: event.pointerId, target: event.target,
      x: event.clientX, y: event.clientY, dragged: false,
    };
  }, true);
  document.addEventListener("pointermove", (event) => {
    if (gesture && gesture.id === event.pointerId && moved(event)) gesture.dragged = true;
  }, true);
  document.addEventListener("pointerup", (event) => {
    if (!gesture || gesture.id !== event.pointerId) return;
    // Touch/pen and preview dragging can implicitly capture a pointer.
    // Check the actual hit-tested release location too, not just the
    // possibly retargeted pointerup event.
    const hit = document.elementFromPoint(event.clientX, event.clientY);
    releasedTarget = !gesture.dragged && !moved(event) && event.button === 0 &&
      event.target === gesture.target && hit === gesture.target ? gesture.target : null;
    gesture = null;
  }, true);
  document.addEventListener("pointercancel", reset, true);
  window.addEventListener("blur", reset);
  document.addEventListener("click", (event) => {
    // Capture before modal-specific and delegated handlers run, and consume
    // the completed gesture even when this click targets something else.
    eligibleClick = releasedTarget && event.target === releasedTarget && event.detail > 0 ? event : null;
    releasedTarget = null;
    gesture = null;
  }, true);

  window.NgsModalBackdrop = {
    isClick(event, backdrop) {
      return !!backdrop && eligibleClick === event && event.target === backdrop;
    },
  };
})();
