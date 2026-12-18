// Hover tooltips for chart marks that carry a `data-tip` attribute, one listener per chart.
document.querySelectorAll<HTMLElement>("[data-chart]").forEach((chart) => {
  const tip = document.createElement("div");
  tip.className = "chart-tip";
  tip.setAttribute("role", "tooltip");
  chart.appendChild(tip);
  let current: HTMLElement | null = null;

  chart.addEventListener("mousemove", (e) => {
    const mark = (e.target as Element).closest<HTMLElement>("[data-tip]");
    if (!mark) {
      tip.style.display = "none";
      current = null;
      return;
    }
    if (mark !== current) {
      current = mark;
      tip.textContent = mark.dataset.tip ?? "";
      tip.style.display = "block";
    }
    const box = chart.getBoundingClientRect();
    let left = e.clientX - box.left + 12;
    let top = e.clientY - box.top - tip.offsetHeight - 8;
    if (left + tip.offsetWidth > box.width) left = Math.max(0, e.clientX - box.left - tip.offsetWidth - 12);
    if (top < 0) top = e.clientY - box.top + 16;
    tip.style.left = `${left}px`;
    tip.style.top = `${top}px`;
  });
  chart.addEventListener("mouseleave", () => {
    tip.style.display = "none";
    current = null;
  });
});
