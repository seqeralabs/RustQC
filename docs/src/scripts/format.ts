export const mmss = (s: number) => {
  const t = Math.round(s);
  return `${Math.floor(t / 60)}:${String(t % 60).padStart(2, "0")}`;
};
export const gb = (v: number, digits = 1) => `${v.toFixed(digits)} GB`;
