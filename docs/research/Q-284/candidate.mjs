/** Q284 proposed semantics: first AVAILABLE OBSERVED frame of a crossing.
 * Does not claim an exact intra-day transition or require client simulation.
 * This intentionally follows existing static Q269 semantics for all IX views. */
export function firstRecordedCrossing(win,trace=1e-6){
 for(let j=1;j<win.rows.length;j++){
  const a=win.rows[j-1],b=win.rows[j];
  if(a.reading&&b.reading&&Number.isFinite(a.reading.outside)&&Number.isFinite(b.reading.outside)
   &&a.reading.outside<trace&&b.reading.outside>=trace&&b.ms>=win.start&&b.ms<=win.end)
    return b.ms;
 }
 return null;
}
