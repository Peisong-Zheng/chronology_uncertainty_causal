// Build an offline, design-only presentation and a linked research mind map.
// Only saved design parameters and status files are read. No estimator is run.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const OUT = path.dirname(HERE);
const ROOT = path.dirname(OUT);
const C = { ink:'#173447', muted:'#526674', pale:'#F8FAF8', line:'#CCD6D9',
  blue:'#236789', teal:'#168075', amber:'#AC6427', purple:'#76558B', grey:'#6F7882',
  blueBg:'#EEF5F8', tealBg:'#EDF7F3', amberBg:'#FCF4E9', greyBg:'#F1F2F3' };
const MAIN = 'data/processed/02_check_causal_pipeline/matched_shapes';
const ESC = 'data/processed/02_3_check_uncertainty_escalation/matched_shapes';
const read = p => fs.readFileSync(path.join(ROOT,p),'utf8').replace(/^\uFEFF/,'');
const params = JSON.parse(read(`${MAIN}/parameters.json`));
const status = JSON.parse(read(`${ESC}/run_status.json`));
if (params.science.n_members !== 10 || status.pending_pairs !== 2970) {
  throw new Error('The saved design or progress has changed. Review the presentation before rebuilding.');
}
const esc = s => String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
function text(x,y,lines,size=28,color=C.ink,weight=400,anchor='start') {
  if (!Array.isArray(lines)) lines=String(lines).split('\n');
  return `<text x="${x}" y="${y}" font-size="${size}" fill="${color}" font-weight="${weight}" text-anchor="${anchor}">${lines.map((s,i)=>`<tspan x="${x}" dy="${i?size*1.28:0}">${esc(s)}</tspan>`).join('')}</text>`;
}
function wrap(s,width,size=26) {
  const max=Math.floor(width/(size*.52)); let lines=[], line='';
  for (const word of s.split(' ')) {
    if (line && (line+' '+word).length>max) {lines.push(line); line=word;} else line+=(line?' ':'')+word;
  }
  if(line) lines.push(line); return lines;
}
function rect(x,y,w,h,fill='white',stroke=C.line,r=4,sw=2) {
  return `<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" fill="${fill}" stroke="${stroke}" stroke-width="${sw}"/>`;
}
function line(x1,y1,x2,y2,color=C.line,width=2,dash='') {
  return `<path d="M${x1},${y1} L${x2},${y2}" fill="none" stroke="${color}" stroke-width="${width}"${dash?` stroke-dasharray="${dash}"`:''}/>`;
}
function arrow(x1,y1,x2,y2,color=C.ink,width=3) {
  const angle=Math.atan2(y2-y1,x2-x1), a=13, b=6;
  const px=x2-a*Math.cos(angle),py=y2-a*Math.sin(angle);
  return line(x1,y1,x2,y2,color,width)+`<path d="M${x2},${y2} L${px-b*Math.sin(angle)},${py+b*Math.cos(angle)} L${px+b*Math.sin(angle)},${py-b*Math.cos(angle)} Z" fill="${color}"/>`;
}
function connect(x1,y1,x2,y2,color=C.line,width=3) {
  const mid=(x1+x2)/2;
  return `<path d="M${x1},${y1} C${mid},${y1} ${mid},${y2} ${x2},${y2}" fill="none" stroke="${color}" stroke-width="${width}"/>`;
}
function node(x,y,w,h,title,body=[],color=C.blue,fill='white',size=28) {
  if(!Array.isArray(body)) body=wrap(body,w-38,24);
  return rect(x,y,w,h,fill,color,4,2)+text(x+19,y+38,title,size,color,600)+text(x+19,y+77,body,24,C.ink);
}
function circle(x,y,r,label,color=C.blue,fill='white') {
  return `<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="${color}" stroke-width="3"/>`+text(x,y+12,label,36,color,600,'middle');
}
function label(x,y,title,body,color=C.blue,w=450) {
  return line(x,y-23,x,y+65,color,5)+text(x+18,y,title,30,color,600)+text(x+18,y+43,Array.isArray(body)?body:wrap(body,w-30,25),25);
}
function table(x,y,width,columns,rows,opts={}) {
  const fractions=opts.widths||columns.map(()=>1/columns.length), rh=opts.rowHeight||73;
  const size=opts.fontSize||24, headerH=56;
  let out=rect(x,y,width,headerH,C.blueBg,'none',0), xx=x;
  columns.forEach((v,i)=>{out+=text(xx+14,y+36,v,size,C.blue,600);xx+=width*fractions[i];});
  rows.forEach((row,ri)=>{
    let xx=x,yy=y+headerH+ri*rh;
    if(ri%2===0)out+=rect(x,yy,width,rh,'#F3F6F6','none',0);
    row.forEach((v,i)=>{const ls=Array.isArray(v)?v:wrap(v,width*fractions[i]-30,size);out+=text(xx+14,yy+32,ls,size,C.ink,i===0?600:400);xx+=width*fractions[i];});
    out+=line(x,yy+rh,x+width,yy+rh,C.line,1);
  });return out;
}
const slides=[];
function slide(title,section,body,notes,sources=[],backup=false,subtitle='') {
  const n=slides.length+1;
  const svg=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 900" role="img" aria-label="${esc(title)}" style="font-family:'Segoe UI',Arial,sans-serif">`+
    rect(0,0,1600,900,C.pale,'none',0)+text(64,82,title,44,C.ink,600)+
    (subtitle?text(66,128,subtitle,25,C.muted):'')+line(64,153,1536,153,C.line,1.5)+body+
    line(64,831,1536,831,C.line,1)+text(66,869,section+(backup?'  /  Backup':''),19,C.muted)+text(1535,869,String(n).padStart(2,'0'),20,C.muted,600,'end')+'</svg>';
  slides.push({n,title,section,svg,notes,sources,backup});
}
const S={plan:'agent/02_shape_study_plan.md', sys:'SYSTEM_DESIGN.md', guide:'AGENTS.md',
  sampling:'agent/02_4_sampling_sensitivity_plan.md', memory:'agent/02_8_memory_sensitivity_plan.md',
  common:'agent/03_common_driver_plan.md', cross:'agent/03_1_process_chronology_cross_plan.md',
  models:'agent/03_2_driver_error_models_plan.md', archive:'ARCHIVE_INDEX.md',
  tbk:'agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_tbk_chronology_plan.md',
  excitation:'agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_1_tbk_excitation_plan.md',
  old:'agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/'};

// 01: a deliberately simple opening, with a compact conceptual map.
slide('Chronology uncertainty and causal inference','Research design',
  text(80,255,['Can uncertain dates change our','interpretation of a climate mechanism?'],55,C.ink,600)+
  text(82,405,'A controlled study of timing uncertainty in simulated climate records',28,C.muted)+
  node(82,525,400,150,'Known physical relationship',['One-way influence or','no direct influence'],C.blue)+
  arrow(493,602,585,602,C.muted)+node(598,525,400,150,'Uncertain chronologies',['Keep the record values','and change their dates'],C.teal)+
  arrow(1009,602,1101,602,C.muted)+node(1115,525,400,150,'Inferred relationship',['Which arrows remain,','appear, or become unresolved?'],C.amber)+
  text(82,772,'Supervisory discussion · 4 December 2026 · Experimental design only',25,C.muted),
  'The project asks how uncertainty in the timing of climate records can change the relationship inferred between them. We use systems with known generating equations so that the inferred relationship can be compared with a stated truth. This presentation contains the design, its controls and the project architecture. It intentionally omits numerical performance results. The suggested main route is slides 1–21, with technical details in slides 22–25.',[S.plan,S.sys]);

slide('Where chronology enters the inference','Motivation',
  node(76,213,310,140,'Physical system',['Simulated values evolve','with a known interaction'],C.blue)+
  arrow(396,284,451,284)+node(462,213,310,140,'Observed values',['Values at sample positions','retain their identity'],C.blue)+
  arrow(782,284,837,284)+node(848,213,310,140,'Assigned ages',['Ages may stretch or','compress local timing'],C.teal)+
  arrow(1168,284,1223,284)+node(1234,213,290,140,'Causal evidence',['Compare records','on a shared time grid'],C.amber)+
  text(83,440,'The intervention',34,C.teal,600)+
  text(83,494,['Hold each history and its values fixed.','Change the dates attached to those values.','Interpolate every accepted record onto the same analysis grid.'],30)+
  text(83,674,'The comparison',34,C.blue,600)+
  text(83,726,['Compare each uncertain input with its own accurate-age reference.','This evaluates chronology distortion within a fixed resampling workflow.'],28),
  'A chronology perturbation changes horizontal positions, not the sampled physical values. A method that requires a common regular grid then receives a resampled version of the two perturbed records. Interpolation is therefore part of the tested analysis chain. The active main study removes the earlier preliminary thinning step. It retains native observations every 20 years and does not add measurement noise. Process noise remains in the generating equations.',[S.plan,S.guide]);

const overviewNodes=[
  [74,211,440,145,'1  Known truth',['Three two-variable systems','Memory and interaction held fixed'],C.blue,5],
  [74,435,440,145,'2  Controlled dating error',['Shape, overlap and assignment','Magnitude matched across shapes'],C.teal,7],
  [74,659,440,145,'3  Evidence and evaluation',['Four methods, common inputs','Arrows, ambiguity and native scores'],C.blue,15],
  [1084,211,440,145,'4  Main experiments',['Eleven pairings at 20-year RMS','The same pairings at four levels'],C.teal,10],
  [1084,435,440,145,'5  Existing controls',['Sampling, memory and coupling','Three-variable common driving'],C.amber,17],
  [1084,659,440,145,'6  Separate extensions',['Technical implementation checks','Archived physical-model pilot'],C.grey,20]
];
let ov='';overviewNodes.forEach(([x,y,w,h,t,b,c,n])=>{ov+=connect(x<800?514:1084,y+h/2,x<800?609:989,498,c,3);ov+=`<a href="#s${n}">${node(x,y,w,h,t,b,c)}</a>`;});
ov+=node(609,405,380,186,'Research architecture',['Does the dating scheme','change the inferred','causal relationship?'],C.ink,C.blueBg,31);
slide('The project at a glance','Research map',ov,
  'Read the map around the central question. The main design controls the generating system and changes only the dating scheme. The four methods receive the same inputs and retain their own evidence definitions. Existing sampling, memory and common-driver branches address different threats to interpretation. Their old settings are preserved, and they have not been silently merged with the new matched-RMS design. Click a branch to open its explanation, or use Full map for the expanded project map.',[S.plan,S.archive]);

slide('The questions and the comparisons that test them','Main questions',
  label(86,244,'Q1  Distribution within each record',['At comparable total error, does it matter','where uncertainty is concentrated?'],C.blue,660)+
  node(856,204,640,128,'Compare error shapes',['C–C, L–L, E–E and aligned J–J'],C.blue)+
  label(86,438,'Q2  Overlap between records',['Does sharing reliable time intervals matter','when each record keeps the same error geometry?'],C.teal,690)+
  node(856,398,640,128,'Compare J window arrangements',['Aligned A–A / B–B versus separated A–B / B–A'],C.teal)+
  label(86,632,'Q3  Assignment to X and Y',['Does placing diffuse versus localized error','on the driver or response change the inference?'],C.amber,690)+
  node(856,592,640,128,'Exchange C and J between records',['C–A / C–B versus A–C / B–C'],C.amber)+
  text(88,788,'The magnitude experiment repeats all three comparisons at RMS targets of 10, 20, 40 and 80 years.',26,C.muted),
  'Here shape means the distribution of uncertainty intensity through record age. These three questions are related but use distinct controls. The overlap comparison reuses each record-specific J age package. The assignment comparison exchanges constant and localized uncertainty while keeping the physical X-to-Y direction fixed. Because X and Y differ in memory and signal composition, the assignment experiment concerns these asymmetric systems rather than a universal importance of driver dating.',[S.plan]);

let systems='';
[['Linear influence','g(X) = X / Sx','One direct X-to-Y influence',C.blue],['Nonlinear influence','g(X) = normalized tanh(X / Sx)','A saturating direct influence',C.teal],['Independent control','Coupling coefficient = 0','No cross-variable influence',C.grey]].forEach((d,i)=>{
  const x=83+i*510;
  systems+=text(x,234,d[0],33,d[3],600)+circle(x+80,355,48,'X',d[3])+circle(x+345,355,48,'Y',d[3]);
  if(i<2)systems+=arrow(x+140,355,x+283,355,d[3])+text(x+207,320,'20 yr',24,d[3],400,'middle');
  else systems+=text(x+213,365,'no link',25,C.muted,400,'middle');
  systems+=text(x,465,d[1],24)+text(x,514,d[2],24,C.muted);
});
systems+=line(84,581,1512,581)+text(84,643,'Every system retains internal memory and stochastic innovations',33,C.ink,600)+text(84,698,['X and Y can each be persistent even when no cross-link exists.','The same innovation draws pair the linear, nonlinear and independent comparisons.'],29);
slide('Known truth: two records and three systems','Generating systems',systems,
  'The generating equations define a cross-variable truth of X-to-Y only in both coupled systems and no cross-variable links in the independent control. Both records retain autoregressive self-memory. The nonlinear transformation is a centered, variance-normalized monotonic tanh function under the theoretical Gaussian driver distribution. It is one specified nonlinearity, not a benchmark spanning arbitrary nonlinear processes. The normalization and full equations are in the backup section.',[S.sys,S.plan]);

slide('Interaction delay, memory and observation support','Fixed controls',
  node(82,215,440,205,'20 years',['One process step','The imposed X-to-Y delay','The observation and analysis spacing'],C.blue,C.blueBg,45)+
  node(582,215,440,205,'500 / 200 years',['X / Y intrinsic memory','How quickly a disturbance decays','Separate from the interaction delay'],C.teal,C.tealBg,45)+
  node(1082,215,440,205,'30 thousand years',['Generated record duration','Analyze ages 29–1 kyr BP','1,401 points on the common grid'],C.amber,C.amberBg,40)+
  label(86,516,'Hold the dynamics fixed',['Long-run coupling gain K = 4 in coupled systems.','Background variability and process noise follow the same equations.'],C.blue,1410)+
  label(86,680,'Hold the observation rule fixed',['All native observations enter the main experiment.','Zero added measurement noise, fixed grid, no extrapolation.'],C.teal,1410),
  'The process delay is one 20-year step. Intrinsic memories are e-folding decay times of 500 and 200 years, giving autoregressive coefficients exp(-20/T). A long memory is not an additional propagation delay. Driven Y also inherits persistence from X. The retained record spans 30 kyr and the common analysis interval spans 28 kyr. One-kyr margins allow chronology deformation, but every accepted member must actually cover the analysis grid. BP age decreases as physical time advances.',[S.sys,S.plan]);

const raw=read(`${MAIN}/shape_envelopes.csv`).trim().split(/\r?\n/);
const head=raw.shift().split(',');const rows=raw.map(s=>Object.fromEntries(s.split(',').map((v,i)=>[head[i],v])));
function shapePlot(kind,x,y,w,h,color){
  const rowsFor=rows.filter(r=>r.level==='2'&&r.shape===kind);const pts=rowsFor.filter((r,i)=>i%3===0||i===rowsFor.length-1);
  const yy=v=>y+h-v/3*(h-30),xx=v=>x+(30-v)/30*w;
  let d=pts.map((r,i)=>`${i?'L':'M'}${xx(+r.age_kyr).toFixed(2)},${yy(+r.normalized_shape).toFixed(2)}`).join(' ');
  return line(x,y+h,x+w,y+h,C.line,2)+`<path d="${d}" fill="none" stroke="${color}" stroke-width="4"/>`+text(x,y+h+33,'30',21,C.muted)+text(x+w,y+h+33,'0',21,C.muted,400,'end');
}
let shapeBody=text(82,182,'Height: normalized uncertainty envelope (dimensionless)',21,C.muted);[['C','Constant','Every part has the same envelope',C.blue],['L','Linear','Uncertainty increases toward older ages',C.teal],['E','Exponential','A stronger concentration at older ages',C.amber]].forEach((d,i)=>{
  const x=82+i*510;shapeBody+=text(x,221,`${d[0]}  ${d[1]}`,32,d[3],600)+shapePlot(d[0],x,262,430,137,d[3])+text(x,468,wrap(d[2],440,25),25);
});
shapeBody+=text(82,583,'J  Localized uncertainty',33,C.purple,600)+shapePlot('JA',580,537,910,137,C.purple)+shapePlot('JB',580,537,910,137,C.amber)+text(82,636,['Three compact windows','Two placements: A and B','Same number and width at every level'],25)+
  text(590,760,'Older ages on the left · Age (kyr BP) · Envelope shapes use a common normalization',23,C.muted)+
  text(82,799,'A: purple     B: amber',23,C.muted);
slide('Error shape describes where uncertainty is concentrated','Chronology shapes',shapeBody,
  'These curves reproduce the saved normalized envelope shapes from the active design. They show design geometry, not estimated errors or causal outcomes. Each envelope has unit time-weighted mean square over the 29–1 kyr interval. Amplitude calibration then sets the total member-error RMS. J has three compact 2.8-kyr windows with zero background outside them. Its A and B placements have disjoint nonzero supports. A and B name envelope locations, not shared random error curves. L and E use the original 0–30 kyr domain, and E has curvature two.',[S.plan,`${MAIN}/shape_envelopes.csv`]);

slide('A chronology ensemble has two uncertainty layers','Chronology construction',
  node(82,232,360,150,'True sample ages',['Known to the simulator','Used for evaluation'],C.blue)+
  arrow(453,307,560,307,C.teal)+node(572,232,420,150,'Uncertain observed center',['One possible dated record','Retained within its history block'],C.teal)+
  arrow(1003,307,1110,307,C.teal)+node(1122,205,395,205,'Ten chronology members',['Drawn around that center','Preserve sample order','Cover the same analysis interval'],C.teal)+
  text(92,482,'Â(t) = A(t) + ecenter(t)',35,C.ink,600)+text(810,482,'A⁽ᵐ⁾(t) = Â(t) + emember(t)',35,C.ink,600)+
  label(86,587,'Coherent errors through time',['Smoothly correlated age errors with a fixed 500-year scale.','X and Y use independent error streams.'],C.blue,1400)+
  label(86,730,'Whole-curve acceptance',['Reject invalid members. Keep the values attached to their samples.'],C.amber,1400),
  'There are two distinct sources of uncertainty. First the simulator creates an uncertain observed chronology around the known true ages. It then generates members around that observed chronology. Members therefore do not secretly use the truth as their center. Center and member errors have temporally correlated Gaussian proposals. X/Y streams are independent. In the active matched-shape design, observed centers are retained, including raw order violations, rather than selected until a favorable center appears. Whole members must be ordered and cover the fixed analysis grid. Exhausted generation is an explicit failure. Ages are never repaired by sorting or clipping.',[S.plan,'toolbox/shape_chronology.py']);

slide('Comparable magnitude means total error after acceptance','Magnitude definition',
  text(85,240,'Population RMS of member ages relative to true ages',35,C.blue,600)+
  text(89,310,'R = √ Ecenter,member [ mean over time { (Amember − Atrue)² } ]',35,C.ink,600)+
  text(89,370,'Retain mean offsets. Average squared errors before taking the square root.',27,C.muted)+
  node(84,449,390,160,'1  Normalize the shape',['Same integrated envelope scale','over the analysis interval'],C.blue)+
  arrow(487,527,571,527)+node(584,449,418,160,'2  Calibrate amplitude',['256 centers × 4 members','Fit using chronology alone'],C.teal)+
  arrow(1015,527,1099,527)+node(1112,449,408,160,'3  Validate separately',['Another 256 × 4 sample','Evaluate matching after rejection'],C.amber)+
  text(86,691,['The target is an average over possible centers and members.','Actual production errors remain visible and are never rescaled to hit the target.'],30)+
  text(86,788,'Targets: 10 / 20 / 40 / 80 years     Main comparison: 20 years',29,C.teal,600),
  'The population target is the square root of the expected time-integrated squared age error divided by the 28-kyr analysis duration. It includes both the uncertain-center and member layers and does not remove mean offsets. It is not the mean of individual curve RMS values, a maximum age error or a pointwise confidence bound. The initial per-layer scale is R/sqrt(2). Calibration precedes causal fitting, with a 1% fitting tolerance and an independent 5% validation tolerance. A/B share one amplitude and receive separate validation checks. These tolerances are numerical design criteria. No calibration result is shown here.',[S.plan]);

let matrix=text(91,223,'Y error shape',29,C.muted)+text(1116,245,['A/B denote the two','J window placements.'],28,C.muted);
const names=['C','L','E','A','B'], selected=new Set(['CC','LL','EE','AA','BB','AB','BA','CA','CB','AC','BC']);
names.forEach((n,i)=>{matrix+=text(380+i*139,240,n,30,C.ink,600,'middle')+text(230,337+i*88,n,30,C.ink,600,'middle');});
matrix+=text(82,495,['X error','shape'],28,C.muted);
names.forEach((a,i)=>names.forEach((b,j)=>{
  const k=a+b,sel=selected.has(k),col=(a===b?C.blue:('AB'.includes(a)&&'AB'.includes(b)?C.teal:C.amber));
  const x=319+j*139,y=281+i*88;
  matrix+=rect(x,y,122,76,sel?(a===b?C.blueBg:col===C.teal?C.tealBg:C.amberBg):'white',sel?col:C.line,3);
  matrix+=text(x+61,y+48,sel?`${a}–${b}`:'·',28,sel?col:'#BAC4C7',sel?600:400,'middle');
}));
matrix+=label(1116,352,'Five diagonal pairs',['Shape comparisons','A–A and B–B also anchor Q2'],C.blue,420)+
  label(1116,508,'Two crossed J pairs',['Overlap comparison','A–B and B–A'],C.teal,420)+
  label(1116,664,'Four C/J assignments',['Assignment comparison','C–A, C–B, A–C, B–C'],C.amber,420)+
  text(90,786,'11 unique uncertain conditions, plus an accurate-age reference for each system and history',28,C.ink,600);
slide('Eleven ordered pairings cover the planned questions','Main comparison',matrix,
  'Rows identify the X envelope and columns identify the Y envelope. Five diagonal pairs support the shape comparison, two crossed J pairs complete the A/B overlap contrast, and four C/J pairs test assignment. A–A and B–B serve both the shape and overlap questions without creating duplicate inputs. C–A differs from A–C. The active design deliberately omits combinations such as C–L because the selected contrasts target the accepted questions. There is one accurate-age reference for each system/history, since zero-error interpolation exactly recovers the native cropped data.',[S.plan]);

function intervalBar(x,y,w,kind,color){
  let out=rect(x,y,w,33,'#E7EDEE','none',0);
  const centers=kind==='A'?[.15,.45,.75]:[.25,.55,.85];
  centers.forEach(c=>out+=rect(x+(1-c-.05)*w,y,w*.1,33,color,'none',0));return out;
}
slide('Overlap of reliable intervals: a paired A/B control','Question 2',
  text(85,224,'Aligned envelopes',34,C.blue,600)+text(868,224,'Separated envelopes',34,C.teal,600)+
  text(86,317,'X: A',28)+intervalBar(208,290,480,'A',C.purple)+text(86,406,'Y: A',28)+intervalBar(208,379,480,'A',C.purple)+
  text(869,317,'X: A',28)+intervalBar(991,290,480,'A',C.purple)+text(869,406,'Y: B',28)+intervalBar(991,379,480,'B',C.amber)+
  text(208,473,'70% outside both uncertain supports',26,C.blue,600)+text(991,473,'40% outside both uncertain supports',26,C.teal,600)+
  text(88,575,'Balanced contrast',33,C.ink,600)+text(89,635,'Mean(A–A, B–B) − Mean(A–B, B–A)',37,C.teal,600)+
  text(89,706,['Each record keeps its own age package when paired with the other record.','Matching envelope locations does not make the random age errors identical.'],28)+
  text(89,795,'Bars show defined J support, not a constant error amplitude. Older ages lie to the left.',23,C.muted),
  'J has three windows whose total defined width is 30% of the analysis interval. Aligned placement leaves 70% outside both uncertain supports, while separated placement leaves 40%. These are designed geometric fractions, not estimated reliability probabilities. The smooth bell amplitude inside a support is not rectangular, even though the schematic support bars are. Both A–A and B–B contribute to the aligned average, and both A–B and B–A contribute to the separated average. The counterbalanced contrast reduces dependence on one favored set of windows. Use the same contrast for each outcome or native-score quantity, with its meaning and denominator stated.',[S.plan]);

slide('Assignment of uncertainty to the driver and response','Question 3',
  text(86,232,'Diffuse uncertainty on X',33,C.blue,600)+node(89,272,545,137,'X: constant C',['Same driver values and memory'],C.blue)+
  arrow(657,339,899,339,C.ink)+text(775,309,'X causes Y',25,C.ink,600,'middle')+node(921,272,582,137,'Y: localized A or B',['Same response values and memory'],C.purple)+
  text(86,493,'Diffuse uncertainty on Y',33,C.teal,600)+node(89,533,545,137,'X: localized A or B',['Exchange the uncertainty assignment'],C.purple)+
  arrow(657,600,899,600,C.ink)+text(775,570,'X causes Y',25,C.ink,600,'middle')+node(921,533,582,137,'Y: constant C',['Keep the physical direction fixed'],C.teal)+
  text(89,750,'Balanced contrast: Mean(C–A, C–B) − Mean(A–C, B–C)',33,C.amber,600)+
  text(89,796,'Interpretation is conditional on the different dynamics and memories of X and Y.',25,C.muted),
  'The physical equations do not reverse. We change which record receives diffuse constant uncertainty and which receives a localized J envelope. Two J placements enter each side of the comparison. Chronology packages are reused across the relevant combinations. This can reveal asymmetric sensitivity of the inferred relationship to dating X versus Y, but it does not separate causal role from all other X/Y differences. Their memories and signal compositions intentionally remain those of the fixed generating system.',[S.plan,S.sys]);

let levels='';[10,20,40,80].forEach((n,i)=>{const x=84+366*i;levels+=node(x,233,334,185,`${n} years RMS`,['Same 11 pairings','Same three system forms','Same estimator settings'],i===1?C.teal:C.blue,i===1?C.tealBg:'white',33);levels+=text(x,463,i===1?'Main-level pilot':'Magnitude comparison',25,i===1?C.teal:C.muted,600);});
levels+=text(86,571,'Only the chronology amplitude changes between levels',35,C.ink,600)+text(86,626,['J keeps three windows, their positions and their widths.','The magnitude script imports the main level and accurate references without refitting.'],29)+
  text(86,741,'Current status',29,C.teal,600)+text(86,785,'3,969 inputs prepared · 999 main cases imported · 2,970 additional cases await fitting',28,C.ink);
slide('Magnitude repeats the same scientific contrasts','Magnitude experiment',levels,
  'The active escalation design uses total member-error RMS targets of 10, 20, 40 and 80 years. It changes amplitudes, not the count of J windows. Accepted candidates may differ between levels because order rejection can differ. The main-level and accurate-reference cases are imported exactly after input and configuration checks. The total is 3 histories × 3 forms × 11 pairings × 10 members × 4 levels plus 9 accurate references = 3969. As checked for this presentation, only the 999 source cases have been fitted. The remaining 2970 inputs are prepared, not completed causal experiments.',[S.plan,`${ESC}/run_status.json`]);

slide('What is an independent repetition?','Replication and reuse',
  node(84,224,400,158,'Three independent blocks',['Each has a simulated history','and observed chronology centers'],C.blue)+
  connect(484,302,623,237,C.blue)+connect(484,302,623,427,C.blue)+connect(484,302,623,617,C.blue)+
  node(623,183,390,122,'Block 1',['Paired system forms and shapes'],C.blue)+node(623,373,390,122,'Block 2',['Paired system forms and shapes'],C.blue)+node(623,563,390,122,'Block 3',['Paired system forms and shapes'],C.blue)+
  arrow(1026,432,1094,432,C.teal)+node(1107,332,416,205,'Within each package',['One uncertain center','Ten members around that center','Age packages reused across tests'],C.teal)+
  text(86,497,['More members describe','one observed chronology','more densely.'],29,C.muted)+
  text(86,718,'Main experiment: 3 blocks × 3 systems × 11 pairs × 10 members + 9 references = 999 inputs',28,C.ink,600)+
  text(86,785,'Thirty members in a condition represent three histories, not thirty independent climate histories.',27,C.amber),
  'A process realization means one generated value history. A chronology package means an uncertain observed center and its ten accepted members for one record, shape and level. The main pilot pairs these into three independent blocks. Within a block, common innovation draws support comparisons among system forms and the same age packages are reused across relevant shapes and pair assignments. This improves paired comparisons but creates dependencies that must remain explicit. Increasing members stabilizes within-center summaries; it does not replace independent histories or observed centers.',[S.plan,S.guide]);

slide('Four methods examine different aspects of the same records','Causal evidence',
  table(84,212,1432,['Method','Plain-language question','Evidence retained'],[
    ['PCMCI+',['Does a lagged association remain after','conditioning on selected history?'],['Conditional dependence, native arrows','and unresolved orientation']],
    ['Liang–Kleeman information flow',['Does one variable contribute to the','rate of uncertainty change of another?'],['Normalized information-flow estimates','and the native significance calculation']],
    ['Granger causality',['Does the source history improve','prediction of the target?'],['Restricted versus full regression,','directional tests and saved fits']],
    ['CCM with lag screening',['Can one state reconstruct the other,','with temporally compatible lag behavior?'],['Reconstruction skill, surrogate evidence','and paired lag-library diagnostics']]
  ],{widths:[.28,.36,.36],rowHeight:122,fontSize:25})+
  text(87,797,'Native scores have different meanings and units. Compare changes within each method.',27,C.muted),
  'PCMCI+ uses Tigramite with Gaussian-process regression and distance correlation, abbreviated GPDC. LKIF is Liang–Kleeman information flow using the corrected native package. GC uses the existing statsmodels fixed-order regression and directional SSR-F test. CCM is convergent cross mapping from PyEDM. CCM-LS names the complete significance-plus-lag-screen workflow used here. The software and settings remain fixed across chronology conditions. This comparison does not force their different evidence quantities or unresolved categories into a common physical strength scale.',[S.guide,'toolbox/causal.py']);

slide('The outputs distinguish different changes in inference','Evaluation design',
  node(84,220,380,150,'Each analyzed input',['Native outputs','Both tested directions'],C.blue)+
  connect(464,296,598,252,C.blue)+connect(464,296,598,477,C.blue)+connect(464,296,598,700,C.blue)+
  node(598,190,905,169,'Directional decisions',['Is the true direction retained? Does a reverse direction appear?','Keep unresolved orientation and unavailable decisions explicit.'],C.blue)+
  node(598,415,905,169,'Continuous evidence',['Pair each native score with its own accurate-age reference.','Keep finite successful scores even when the test is nonsignificant.'],C.teal)+
  node(598,640,905,151,'Ensemble summaries',['Report within-center support, usable counts and exact graph recovery.','A support fraction is not a probability that the causal claim is true.'],C.amber)+
  text(85,506,['Correct graph:','X to Y only','in coupled systems.'],28)+
  text(85,667,['Independent control:','neither cross-arrow.'],28),
  'Exact graph recovery requires the known directions and no unresolved or unavailable evidence. Component arrow and unresolved proportions can overlap, so they must not be summed into an exclusive partition unless a separately defined complete-state table is used. Recovery and component fractions retain requested denominators. Within-center support q uses members with usable decisions in both directions and retains the usable count. The 0.9 reporting threshold is not a calibrated probability. Native-score differences use each history/form’s own accurate reference. Retain unsuccessful or unfavorable evidence instead of rerunning it selectively.',[S.plan,S.guide]);

slide('Existing sensitivities test alternative explanations','Independent branches',
  node(84,218,455,177,'Sampling and interpolation',['Observation density','Irregular gaps and asynchrony','Old-sparse / young-sparse records'],C.amber,C.amberBg)+
  node(574,218,455,177,'Intrinsic memory',['X: 500 or 100 years','Y: 200 or 40 years','All four combinations'],C.amber,C.amberBg)+
  node(1064,218,455,177,'Coupling strength',['Long-run gain K = 1, 2 or 4','Accurate uniform records','Paired innovations across gains'],C.amber,C.amberBg)+
  label(88,507,'02_4  Sampling control',['Exact ages isolate sampling and interpolation. Fixed gap multisets separate','irregularity, synchrony and the placement of sparse intervals.'],C.amber,1420)+
  label(88,658,'02_8  Memory control',['Compare each perturbed record with its own accurate-age references.','Keep coupling gain and background noise scales controlled.'],C.amber,1420)+
  text(87,799,'These existing studies use historical settings. Their redesign for the matched-RMS main study is deferred.',25,C.muted),
  'The completed sampling branch uses accurate ages, one history per form, regular intervals of 20/40/80/160 years, and irregular interval CVs of 0.25/0.75 at a fixed mean of 80 years. It crosses A/B sampling masks and relocates the same long intervals to older or younger ends, for 492 inputs. Sampling-mask A/B labels are unrelated to the J-envelope A/B labels. The memory branch has four memory combinations, three forms, three histories, two accurate references and ten shared historical C-C members, for 432 inputs. Its existing chronology package is not the new matched-RMS design. The coupling branch compares K=1/2/4 on accurate uniform linear/nonlinear records, with three paired histories. Its purpose is native-score sensitivity, not a chronology sweep.',[S.sampling,S.memory,`${S.old}02_1_check_coupling_strength.py`]);

function commonGraph(x,y,direct){
  return circle(x+215,y,45,'Z',C.amber)+circle(x+70,y+180,45,'X',C.blue)+circle(x+360,y+180,45,'Y',C.teal)+
    arrow(x+183,y+36,x+99,y+141,C.amber)+arrow(x+247,y+36,x+331,y+141,C.amber)+
    (direct?arrow(x+129,y+180,x+301,y+180,C.ink):text(x+215,y+189,'no direct link',23,C.muted,400,'middle'));
}
slide('Common driving separates association from direct influence','Three-variable branch',
  text(87,227,'Common driver only',33,C.blue,600)+commonGraph(103,310,false)+
  text(739,227,'Common driver + direct X to Y',33,C.teal,600)+commonGraph(850,310,true)+
  text(86,588,'Compare pairwise X/Y analysis with analysis that also includes Z',33,C.ink,600)+
  text(86,646,['Four age assignments: accurate, only Z uncertain, only X/Y uncertain, all uncertain.','Primary target: exclude a spurious direct X–Y relation and retain a real one.'],28)+
  text(86,749,'Linear systems · Fixed memories Z/X/Y = 500/200/200 years · Existing 03 pilot: 192 inputs',26,C.amber,600)+
  text(86,797,'X and Y can be correlated in the common-driver-only system. CCM remains an unadjusted comparator.',24,C.muted),
  'In the first three-variable system Z drives X and Y, but X has no direct effect on Y. The second adds the direct X-to-Y term. These are different generating systems, not labels H0 and H1 for one statistical test. Both retain independent innovations, fixed memory and one-step direct delays. The original design has three histories and ten members per uncertain assignment, plus two accurate references for each history/system. PCMCI+, LKIF and GC receive pairwise and three-variable analyses. CCM remains pairwise. The research scope concerns the X–Y relation, not recovery of the full common-driver network. This branch retains the old chronology and mild sampling settings.',[S.common]);

let crossing=text(87,226,'03_1  Cross values with age schemes',33,C.amber,600)+text(87,277,['Rows: three simulated X/Y/Z histories','Columns: three saved Z chronology packages'],26,C.muted);
['Z scheme 1','Z scheme 2','Z scheme 3'].forEach((t,i)=>crossing+=text(347+i*207,356,t,24,C.ink,600,'middle'));
for(let i=0;i<3;i++){crossing+=text(88,429+i*99,`History ${i+1}`,25,C.ink,600);for(let j=0;j<3;j++){crossing+=rect(246+j*207,385+i*99,190,82,i===j?C.amberBg:'white',C.amber)+text(341+j*207,435+i*99,'10 members',23,C.ink,400,'middle');}}
crossing+=node(961,222,554,205,'03_2  Change the Z error setting',['C, L, E and J','Reuse the same three-by-three crossing','Keep X and Y accurately dated'],C.amber)+
  text(965,498,'What does the contrast separate?',30,C.ink,600)+text(965,548,['A feature of the simulated history','A feature of the dating scheme','A particular combination of both'],27)+
  text(87,746,'Nine cells still contain only three simulated histories. Pairwise X/Y evidence is reusable.',28,C.muted)+
  text(87,796,'The historical C/L/E/J settings have unequal overall RMS. A matched-RMS redesign remains deferred.',25,C.amber,600);
slide('Histories and dating schemes are distinct experimental factors','Common-driver diagnostics',crossing,
  'Each Z scheme contains one uncertain observed center and its ten accepted members. Reassigning that entire scheme to the three existing simulated histories separates row-associated and column-associated patterns descriptively. It does not create nine independent histories or a formal variance decomposition. Both structures are retained. Experiment 03_1 contains 180 crossed uncertain inputs plus 12 accurate references, with diagonal evidence imported from 03. Experiment 03_2 repeats the crossing under C/L/E/J and contains 720 uncertain inputs plus 12 references. C/L/E have 40-year old-end peak proposal SDs, whereas J has five 10-year peaks. Therefore these older type comparisons do not isolate shape at equal overall RMS.',[S.cross,S.models]);

slide('The physical-model branch is preserved separately','Archived extension',
  text(86,226,'TBK four-box bipolar seesaw model',35,C.grey,600)+
  node(84,295,285,125,'South T1',['Endpoint record X'],C.grey)+line(383,357,445,357,C.grey,3)+
  node(460,295,285,125,'South T2',['Interior state'],C.grey)+line(759,357,821,357,C.grey,3)+
  node(836,295,285,125,'North T3',['Interior state'],C.grey)+line(1135,357,1197,357,C.grey,3)+
  node(1212,295,303,125,'North T4',['Endpoint record Y'],C.grey)+
  text(86,473,'Schematic box ordering. Transport, diffusion and restoring couple the states.',27,C.muted)+
  label(87,567,'04  Chronology experiment',['Keep the four-box core and intrinsic noise. Perturb both endpoint chronologies','at per-layer SDs of 20, 50, 100 and 200 years, plus accurate ages.'],C.grey,1410)+
  label(87,716,'04_1  Accurate-age identification checks',['Vary stochastic excitation and separate the known forced response.','Baseline identifiability is a separate question from added chronology error.'],C.grey,1410),
  'TBK is an existing four-box physical model with an externally prescribed circulation evolution, transport, diffusion, restoring and intrinsic process noise. The connecting lines in this schematic indicate box ordering only; they are not a complete causal graph or a unique endpoint truth. The actual physical model contains reciprocal dependencies, including global restoring, and two hidden interior states in the endpoint analysis. Experiment 04_0 inspects records and chronology construction. Experiment 04 uses three histories and ten members at four nonzero C-C levels, for 123 inputs. Experiment 04_1 holds ages accurate and compares baseline, tenfold noise, hundredfold noise and a model-assisted random-response series, plus a separate ParCorr diagnostic. The user archived this branch. It is not included in the current bivariate main line and no result is shown here.',[S.tbk,S.excitation,'agent/archives/04_tbk_20261123T1706395006455Z/README.md']);

slide('Research structure for the supervisory discussion','Discussion',
  node(84,213,1431,115,'Core claim to investigate',['How the distribution and pairing of chronology uncertainty alter inferred causal relationships'],C.blue,C.blueBg,32)+
  node(84,394,432,189,'Current main line',['Shape at matched RMS','Overlap of reliable intervals','Assignment to X and Y'],C.teal)+
  node(584,394,432,189,'Supporting controls',['Sampling and interpolation','Intrinsic memory and coupling','Method and numerical diagnostics'],C.amber)+
  node(1084,394,432,189,'Broader mechanism question',['Common-driver adjustment','Full physical-model issues','Future empirical application'],C.grey)+
  text(86,668,'Decisions for discussion',32,C.ink,600)+
  text(86,722,['Which contrast should carry the main argument, and what mechanism would explain it?','How much independent replication is needed before extending the study?','Which existing controls need rebuilding under the new matched-RMS design?'],28),
  'The proposed structure keeps scientific questions ahead of the script inventory. The active bivariate pilot is complete and the multi-magnitude inputs are prepared. Sampling, memory and three-variable redesigns remain future decisions, and the TBK branch is archived. The intended contribution is a controlled explanation of setting-specific behavior and directional guidance, not a universal ranking of causal methods or a safe age-error threshold for real archives. The discussion can settle the central contrast, the mechanism to test, the scale of independent replication, and which older controls are needed for that claim. No new experiment is launched by this presentation.',[S.plan,S.guide,S.archive]);

slide('Generating equations and parameter controls','Technical detail',
  text(86,235,'Xₜ = aₓ Xₜ₋₁ + uₜ',36,C.blue,600)+text(86,310,'Yₜ = aᵧ Yₜ₋₁ + c g(Xₜ₋₁) + vₜ',36,C.teal,600)+
  text(86,404,'aᵢ = exp(−20 / Tᵢ)       c = (1 − aᵧ)K',33)+
  text(86,470,'SD(u) = Sₓ √(1 − aₓ²)       SD(v) = Sᵧ √(1 − aᵧ²)',32)+
  text(86,560,'Linear: g(X) = z, where z = X / Sₓ',30)+
  text(86,613,'Nonlinear: g(X) = tanh(z) / √E[tanh(Z)²], with Z ~ N(0,1)',30)+
  text(86,666,'Independent: c = 0',30)+
  text(86,743,['Tₓ / Tᵧ = 500 / 200 years.  K = 4 for both coupled forms.','Sₓ = 1/√(1−0.95²), Sᵧ = 1/√(1−0.8²).  Innovations are independent Gaussian noise.'],26,C.muted),
  'The equations use physical forward-time indices. Native step and direct delay are 20 years. The nonlinear transform is odd and the theoretical driver is symmetric, so its theoretical mean is zero. The denominator gives unit theoretical variance for the transformed driver. The constants Sx and Sy set background variability and are inherited scale choices, not current autoregressive coefficients. The latter derive from the specified memories. Warm-up is 125 steps before the retained main records. Fixing K and unforced background SD does not force the total variance of driven Y to remain the same under a different memory or transformation.',[S.sys,S.plan],true);

slide('Native settings and the CCM-LS decision chain','Technical detail',
  table(84,204,1433,['Method','Main-study configuration'],[
    ['PCMCI+ / GPDC',['Maximum lag 5 steps, α = pc_α = 0.05, 10,000 null samples','Fixed GP kernel optimizer, directional Holm tests and native graph marks']],
    ['LKIF',['Maximum lag 5, native analytical significance and normalization']],
    ['GC',['Fixed VAR order 1, native directional SSR-F comparison']],
    ['CCM-LS',['E = 3, τ = −1, temporal exclusion 10 steps, library length 300']]
  ],{widths:[.24,.76],rowHeight:91,fontSize:25})+
  node(85,664,420,128,'Original CCM',['Tp = 0, average 10 libraries','100 cut-and-swap surrogates'],C.blue)+
  arrow(517,728,573,728)+node(586,664,420,128,'Paired lag scan',['31 shifts, −300 to +300 years','100 matched random libraries'],C.teal)+
  arrow(1018,728,1074,728)+node(1087,664,430,128,'Lag compatibility',['Past / future / unresolved peak','90% sign rule after significance'],C.amber),
  'For X-to-Y, CCM reconstructs X from Y’s embedded manifold. The original Tp=0 score uses ten random libraries and the original swap-null test. Each of the 100 lag-scan draws uses the same library seed across shifts and common anchors, with no replacement within a library. These draws describe library variability, not independent histories or ordinary bootstrap resampling with replacement. Negative interior stable peaks are temporally compatible; positive stable peaks reject an originally significant arrow; zero, boundary, tied or unstable peaks are unresolved. The screen cannot upgrade a raw nonsignificant arrow. The 90% rule is an engineering criterion. Exact neighbor reuse changes computation, not these settings. GPDCtorch remains a tested candidate rather than the production backend.',[S.guide,'toolbox/causal.py'],true);

slide('Experiment inventory: bivariate designs and controls','Source map',
  table(82,201,1438,['Entry point','Design question','Place in the project'],[
    ['01 inspection notebook',['How do simulated values and','observed chronologies arise?'],['Archived inspection source']],
    ['02 main study',['Matched-RMS shape, J overlap','and C/J assignment'],['Current main pilot, 999 inputs']],
    ['02_3 magnitude',['Repeat the same 11 pairings','at 10 / 20 / 40 / 80-year RMS'],['3,969 prepared, 2,970 fits pending']],
    ['02_1 coupling',['Do native scores respond to','K = 1 / 2 / 4 with exact ages?'],['Existing independent control']],
    ['02_4 sampling',['Density, irregularity, synchrony','and old/young sparsity, exact ages'],['Existing 492-input sensitivity']],
    ['02_8 memory',['Four X/Y memory combinations,','all methods, paired histories'],['Existing 432-input sensitivity']]
  ],{widths:[.25,.43,.32],rowHeight:87,fontSize:24})+
  text(85,804,'Historical 02/02_3: all 16 C/L/E/J pairs at unequal overall RMS. Preserved separately from the rebuilt main line.',23,C.muted),
  'The main and magnitude scripts at the project root are the rebuilt matched-RMS study. The earlier 02/02_3 used all sixteen ordered C/L/E/J type pairings, old per-layer peak-SD levels, variable J peak counts, and mild preliminary irregular sampling. Those levels are not interchangeable with the current total-RMS levels. Earlier root sensitivity scripts are in the readable source archive, with numerical outputs preserved. The archived sampling plan includes an earlier L=0.8 configuration, while later production snapshots use L=300. Use each saved run’s parameter file rather than silently harmonizing historical metadata. This inventory explains purpose, not performance.',[S.plan,S.archive,S.sampling,S.memory,`${S.old}01_inspect_simulated_records.ipynb`,`${S.old}02_1_check_coupling_strength.py`],true);

slide('Experiment inventory: network and implementation branches','Source map',
  table(82,195,1438,['Entry point','Design question','Scope'],[
    ['03 / 03_1 / 03_2',['Common driving, crossed Z age schemes,','then historical C/L/E/J Z errors'],['X–Y relation, fixed linear dynamics','192 / 192 / 732 case inventories']],
    ['04_0 / 04 / 04_1',['Inspect TBK, perturb endpoint ages,','then check accurate-age excitation'],['Archived physical-model branch']],
    ['02_2 CCM lags',['Embedding, library and lag-window','choices on saved records'],['Exploratory parameter notebook']],
    ['02_5 GPDC backends',['Six fixed conditional tests','Native GPDC versus torch variants'],['Backend comparison, not a','production estimator replacement']],
    ['02_6 CCM library length',['Libraries of 350 / 700 / 1119 states','100 paired draws over 31 shifts'],['Library-variability diagnostic']],
    ['02_7 neighbor reuse',['Reuse identical native neighbor','queries across target shifts'],['Numerical equivalence and speed','Later migrated to the toolbox']]
  ],{widths:[.25,.43,.32],rowHeight:88,fontSize:24})+
  text(86,805,'Computational checks preserve scientific settings. They do not add independent experimental replication.',24,C.muted),
  'The three common-driver inventories include reused references and reused native evidence, so their counts should not be added as independent experiments. TBK counts and settings are described in its archived plans. The method notebooks address implementation or parameter interpretation. The current production CCM library length is 300, a later selected setting distinct from the three library sizes in the historical 02_6 diagnostic. The existing GPU comparison does not authorize replacing production CPU GPDC. Workers, caches and neighbor reuse improve computational cost only when the complete same-input numerical evidence is preserved.',[S.cross,S.models,S.tbk,S.excitation,`${S.old}02_2_inspect_ccm_lags.ipynb`,`${S.old}02_5_compare_gpdc_backends.ipynb`,`${S.old}02_6_check_ccm_library_length.ipynb`,`${S.old}02_7_check_ccm_neighbor_reuse.ipynb`],true);

// The complete map is a separate, zoomable vector artifact. Each branch links
// to its explanatory slide; it includes purpose and state, never performance.
const branches=[
  {side:'left',y:350,title:'Scientific questions',c:C.blue,n:4,leaves:[
    ['Shape','Same total RMS, different concentration through time'],
    ['Overlap','Aligned versus separated J uncertainty windows'],
    ['Assignment','Diffuse C on X versus on Y, physical direction fixed']]},
  {side:'left',y:900,title:'Controlled system',c:C.blue,n:5,leaves:[
    ['Known truth','Linear X to Y, nonlinear X to Y, independent control'],
    ['Fixed scales','20-year delay and step, X/Y memory 500/200 years'],
    ['Common observation rule','30 kyr generated, 29–1 kyr analysis, all native samples']]},
  {side:'left',y:1450,title:'Chronology construction',c:C.teal,n:8,leaves:[
    ['Two layers','True ages, uncertain center, members around that center'],
    ['Coherent curves','Independent X/Y streams, 500-year correlation scale'],
    ['Matching and acceptance','Total RMS after order/coverage rejection, separate validation']]},
  {side:'left',y:2000,title:'Methods and evaluation',c:C.blue,n:15,leaves:[
    ['Four methods','PCMCI+/GPDC, LKIF, Granger, CCM with lag screening'],
    ['Separate outcomes','Forward/reverse arrows, unresolved and unavailable evidence'],
    ['Paired evidence','Native-score changes, exact graph recovery, within-center support']]},
  {side:'right',y:350,title:'Current main line',c:C.teal,n:10,leaves:[
    ['02: shape and arrangement','11 pairs, 20-year RMS, 3 blocks × 10 members; pilot complete'],
    ['02_3: magnitude','Same contrasts at 10/20/40/80 years; remaining fits pending'],
    ['Replication','3 independent history/center blocks; members stay nested']]},
  {side:'right',y:900,title:'Existing sensitivities',c:C.amber,n:17,leaves:[
    ['02_1: coupling','Accurate uniform data, K = 1/2/4, paired histories'],
    ['02_4: sampling','Density, gap irregularity, synchrony, sparse-period placement'],
    ['02_8: memory','500/200, 100/200, 500/40, 100/40-year combinations']]},
  {side:'right',y:1450,title:'Common-driver branch',c:C.amber,n:18,leaves:[
    ['03: direct versus common influence','Z drives both records, with/without X to Y; four age assignments'],
    ['03_1: crossed factors','Three simulated histories × three Z age packages'],
    ['03_2: Z chronology settings','C/L/E/J, X/Y accurate; old magnitudes are not RMS-matched']]},
  {side:'right',y:2000,title:'Checks and extensions',c:C.grey,n:25,leaves:[
    ['01, 02_2, 02_5–02_7','Inspection, CCM parameters, GPDC backends, exact neighbor reuse'],
    ['Archived TBK: 04_0, 04, 04_1','Four-box model, endpoint dates, accurate-age excitation checks'],
    ['Later decisions','Rebuild needed sensitivities, extend replication, consider applications']]}
];
const leafSlides=[[7,11,12],[5,6,2],[8,8,9],[15,16,16],[10,13,14],[17,17,17],[18,19,19],[25,20,21]];
let mapInner=rect(0,0,3300,2300,C.pale,'none',0)+text(80,90,'Chronology uncertainty and causal inference',55,C.ink,600)+text(82,145,'Experimental architecture · Design only · Supervisory discussion, 4 December 2026',31,C.muted);
for(const [bi,b] of branches.entries()){
  const bx=b.side==='left'?900:2000, lx=b.side==='left'?80:2510, ly=b.y-160;
  mapInner+=connect(b.side==='left'?1450:1850,1120,b.side==='left'?1310:2000,b.y,b.c,5);
  b.leaves.forEach((l,i)=>{
    const yy=ly+i*126;
    mapInner+=connect(b.side==='left'?900:2410,b.y,b.side==='left'?790:2510,yy+52,b.c,3);
    const target=leafSlides[bi][i];
    mapInner+=`<a href="Study_Design.html#s${target}" data-slide="${target}">${node(lx,yy,710,118,l[0],wrap(l[1],672,25),b.c,'white',29)}</a>`;
  });
  mapInner+=`<a href="Study_Design.html#s${b.n}" data-slide="${b.n}">${rect(bx,b.y-56,410,112,'white',b.c,6,3)+text(bx+205,b.y+10,b.title,31,b.c,600,'middle')}</a>`;
}
mapInner+=rect(1450,1007,400,226,C.blueBg,C.ink,8,4)+text(1650,1075,['Can uncertain dates','change the inferred','causal relationship?'],35,C.ink,600,'middle')+
  text(80,2260,'Blue: shared design     Teal: current main experiments     Amber: existing independent branches     Grey: checks / archived or later extensions',27,C.muted);
const mapSVG=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 3300 2300" role="img" aria-label="Complete research design mind map" style="font-family:'Segoe UI',Arial,sans-serif">${mapInner}</svg>`;
fs.writeFileSync(path.join(OUT,'Research_Map.svg'),mapSVG);

const html=`<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Chronology uncertainty · Research design</title>
<style>
:root{--ink:${C.ink};--muted:${C.muted};--teal:${C.teal};--bg:${C.pale}}*{box-sizing:border-box}body{margin:0;background:#E7ECEC;color:var(--ink);font:16px 'Segoe UI',Arial,sans-serif}button,a{touch-action:manipulation}button{border:1px solid #C4D0D2;background:white;color:var(--ink);padding:8px 13px;border-radius:4px;font:inherit;cursor:pointer}button:hover{background:#EEF5F8}button:focus-visible,a:focus-visible{outline:3px solid #168075;outline-offset:2px}header{height:58px;display:flex;align-items:center;gap:10px;padding:8px 20px;background:#FBFCFC;border-bottom:1px solid #CDD7D9}header strong{font-size:17px;margin-right:auto}#counter{min-width:65px;text-align:center;font-variant-numeric:tabular-nums}main{height:calc(100vh - 58px);display:flex;align-items:center;justify-content:center;overflow:hidden}.slide{display:none;width:min(100vw,calc((100vh - 64px)*16/9));aspect-ratio:16/9;background:var(--bg)}.slide.active{display:block}.slide svg{display:block;width:100%;height:100%}svg a{cursor:pointer}svg a:hover rect{stroke-width:4}#notes{display:none;position:fixed;right:20px;bottom:18px;width:min(620px,90vw);max-height:62vh;overflow:auto;padding:23px;background:#FFF;box-shadow:0 7px 40px #0003;border:1px solid #BCC9CE;line-height:1.55}#notes.open{display:block}#notes h2{margin-top:0;font-size:22px}#notes a{color:#236789;overflow-wrap:anywhere}#notes small{display:block;margin-top:17px}#mapPanel{display:none;position:fixed;inset:58px 0 0;background:var(--bg);overflow:hidden}#mapPanel.open{display:block}#mapTools{position:absolute;z-index:2;left:20px;top:14px;display:flex;gap:8px}#mapView{width:100%;height:calc(100% - 110px);margin-top:60px;cursor:grab;touch-action:none}#mapView:active{cursor:grabbing}#mapView svg{width:100%;height:100%}#toc{display:none;position:fixed;inset:58px 0 0;background:var(--bg);padding:25px 5vw;overflow:auto;z-index:3}#toc.open{display:block}#toc ol{columns:2;column-gap:65px;line-height:1.5}#toc li{break-inside:avoid;margin-bottom:11px;padding-right:10px}#toc a{color:var(--ink);text-decoration:none}#toc a:hover{text-decoration:underline}#toc .backup{color:#6F7882}#help{color:var(--muted);font-size:14px}#mapHint{position:absolute;bottom:12px;left:20px;padding:7px 10px;background:#FFFFFFEA;color:var(--muted);font-size:14px}
@media(max-width:800px){header strong{display:none}header{padding:6px;gap:5px}button{padding:7px 9px}#toc ol{columns:1}}
@media print{@page{size:16in 9in;margin:0}html,body{background:white;margin:0}header,#notes,#mapPanel,#toc{display:none!important}main{display:block;height:auto;overflow:visible}.slide,.slide.active{display:block;width:16in;height:9in;break-after:page;page-break-after:always}.slide:last-child{break-after:auto;page-break-after:auto}.slide svg{width:16in;height:9in}}
</style></head><body><header><strong>Research design</strong><button id="prev" aria-label="Previous slide">←</button><span id="counter"></span><button id="next" aria-label="Next slide">→</button><button id="contents">Contents</button><button id="mapButton">Full map</button><button id="noteButton">Speaker notes</button><button id="fullButton">Full screen</button></header><main id="stage">${slides.map(s=>`<section class="slide" id="s${s.n}" aria-label="Slide ${s.n}: ${esc(s.title)}">${s.svg}</section>`).join('')}</main><aside id="notes" aria-label="Speaker notes"></aside><section id="toc"><h1>Research design</h1><p id="help">Arrow keys or Space: next/previous · M: full map · N: notes · Esc: return to slides</p><ol>${slides.map(s=>`<li class="${s.backup?'backup':''}"><a href="#s${s.n}">${esc(s.title)}${s.backup?' (backup)':''}</a></li>`).join('')}</ol></section><section id="mapPanel"><div id="mapTools"><button id="zoomIn" aria-label="Zoom in">+</button><button id="zoomOut" aria-label="Zoom out">−</button><button id="fitMap">Fit map</button><button id="closeMap">Back to slides</button></div><div id="mapView">${mapSVG}</div><div id="mapHint">Scroll to zoom · Drag to move · Click a branch to open its explanation</div></section>
<script>const SLIDES=${JSON.stringify(slides.map(({svg,...s})=>s)).replaceAll('</','<\/')};let current=1;const q=s=>document.querySelector(s),qa=s=>[...document.querySelectorAll(s)];function show(n){current=Math.max(1,Math.min(SLIDES.length,n));qa('.slide').forEach((s,i)=>s.classList.toggle('active',i+1===current));q('#counter').textContent=String(current).padStart(2,'0')+' / '+SLIDES.length;let s=SLIDES[current-1];q('#notes').innerHTML='<h2>'+s.title+'</h2><p>'+s.notes+'</p><small>Local sources<br>'+s.sources.map(p=>'<a href="../'+p+'" target="_blank" rel="noopener">'+p+'</a>').join('<br>')+'</small>';history.replaceState(null,'','#s'+current);q('#toc').classList.remove('open');q('#mapPanel').classList.remove('open')};q('#prev').onclick=()=>show(current-1);q('#next').onclick=()=>show(current+1);q('#contents').onclick=()=>q('#toc').classList.toggle('open');q('#noteButton').onclick=()=>q('#notes').classList.toggle('open');q('#mapButton').onclick=()=>{q('#toc').classList.remove('open');q('#mapPanel').classList.toggle('open')};q('#fullButton').onclick=()=>document.fullscreenElement?document.exitFullscreen():document.documentElement.requestFullscreen();document.addEventListener('click',e=>{const a=e.target.closest('a');if(a&&(a.dataset.slide||/^#s\\d+$/.test(a.getAttribute('href')||''))){e.preventDefault();show(Number(a.dataset.slide||(a.getAttribute('href').slice(2))))}});document.addEventListener('keydown',e=>{if(e.key==='Escape'){q('#toc').classList.remove('open');q('#mapPanel').classList.remove('open');q('#notes').classList.remove('open');return}if(['ArrowRight','PageDown',' '].includes(e.key)){e.preventDefault();show(current+1)}if(['ArrowLeft','PageUp'].includes(e.key)){e.preventDefault();show(current-1)}if(e.key==='Home')show(1);if(e.key==='End')show(SLIDES.length);if(e.key.toLowerCase()==='n')q('#notes').classList.toggle('open');if(e.key.toLowerCase()==='m')q('#mapPanel').classList.toggle('open')});
const map=q('#mapView svg');let box=[0,0,3300,2300];function setBox(){map.setAttribute('viewBox',box.join(' '))}function zoom(f,cx=.5,cy=.5){let nw=Math.max(650,Math.min(6600,box[2]*f)),nh=nw*2300/3300;box=[box[0]+(box[2]-nw)*cx,box[1]+(box[3]-nh)*cy,nw,nh];setBox()}q('#zoomIn').onclick=()=>zoom(.8);q('#zoomOut').onclick=()=>zoom(1.25);q('#fitMap').onclick=()=>{box=[0,0,3300,2300];setBox()};q('#closeMap').onclick=()=>q('#mapPanel').classList.remove('open');q('#mapView').addEventListener('wheel',e=>{e.preventDefault();let r=map.getBoundingClientRect();zoom(e.deltaY>0?1.12:.89,(e.clientX-r.left)/r.width,(e.clientY-r.top)/r.height)},{passive:false});let drag=null,moved=false;q('#mapView').addEventListener('pointerdown',e=>{drag=[e.clientX,e.clientY,...box];moved=false});window.addEventListener('pointermove',e=>{if(!drag)return;let r=map.getBoundingClientRect();let dx=e.clientX-drag[0],dy=e.clientY-drag[1];if(Math.abs(dx)+Math.abs(dy)>5)moved=true;box=[drag[2]-dx/r.width*drag[4],drag[3]-dy/r.height*drag[5],drag[4],drag[5]];setBox()});window.addEventListener('pointerup',()=>{drag=null});q('#mapView').addEventListener('click',e=>{if(moved){e.preventDefault();e.stopPropagation();moved=false}},true);show(Number((location.hash.match(/s(\\d+)/)||[])[1]||1));window.presentationReady=true;</script></body></html>`;
fs.writeFileSync(path.join(OUT,'Study_Design.html'),html);
fs.writeFileSync(path.join(OUT,'source','map_print.html'),`<!doctype html><html lang="en"><meta charset="utf-8"><title>Research design map</title><style>@page{size:A3 landscape;margin:0}body{margin:0;background:${C.pale}}svg{width:100%;height:99vh;display:block}</style>${mapSVG.replaceAll('href="Study_Design.html','href="../Study_Design.html')}</html>`);

let speaker='# Research design: speaker notes\n\nSupervisory discussion: 4 December 2026. Design only; no causal-performance results.\n\n';
for(const s of slides){speaker+=`## ${String(s.n).padStart(2,'0')} ${s.title}${s.backup?' (backup)':''}\n\n${s.notes}\n\nSources:\n\n`+s.sources.map(p=>`- [${p}](../${p})`).join('\n')+'\n\n';}
fs.writeFileSync(path.join(OUT,'Speaker_Notes.md'),speaker);

const outline={title:'Chronology uncertainty and causal inference',meeting:'2026-12-04',language:'English',design_only:true,slide_count:slides.length,main_slides:21,backup_slides:4,sources:[...new Set(slides.flatMap(s=>s.sources))],slides:slides.map(({svg,...s})=>s)};
fs.writeFileSync(path.join(OUT,'source','outline.json'),JSON.stringify(outline,null,2)+'\n');
for(const p of outline.sources){if(!fs.existsSync(path.join(ROOT,p)))throw new Error('Missing source: '+p);}
fs.writeFileSync(path.join(OUT,'README.md'),`# Research design presentation\n\nPrepared for the supervisory discussion on **4 December 2026**. The presentation introduces the study for readers who have not seen the project. It covers experimental design and project scope, without numerical causal-performance results. All material is in English, following the project convention.\n\n## Open and present\n\n- [Interactive presentation](Study_Design.html): open locally in Chrome or Edge. No internet connection or external library is needed. Use arrow keys or Space to move through the 25 slides.\n- [Presentation PDF](Study_Design.pdf): fixed-layout copy for projection or sharing. Slides 1–21 form the main route, and slides 22–25 are backup details.\n- [Full research map](Research_Map.svg): scalable one-page mind map. In the HTML viewer, click **Full map**, zoom or drag, then click any branch to open its explanation.\n- [Map PDF](Research_Map.pdf): one-page vector copy for reading or printing.\n- [Speaker notes](Speaker_Notes.md): slide explanations and links to the local scientific sources. The HTML viewer also exposes these under **Speaker notes**.\n\nFor a short introduction, use slides 1–5, 7–13, 15–16 and 21. For a longer design discussion, follow the main sequence and open the backup slides as needed. The full map is the reference for locating any branch. Press M for the map, N for notes, Esc to return, and Home to restart.\n\n## Scientific scope\n\nThe current main study compares shape, overlap and record assignment at matched total chronology-error RMS. Its main pilot contains 999 completed inputs. The magnitude branch has 3969 prepared inputs including 999 imported main cases; 2970 additional fits remain pending as checked for this presentation. Existing sensitivity and three-variable branches retain historical settings and await any future redesign. TBK is archived. Completion labels describe execution status only.\n\nThe map distinguishes current questions from historical controls and later directions. The old 16-pair error study used unequal overall error magnitudes. Its levels are not equivalent to the new 10/20/40/80-year total-RMS targets. The production methods remain unchanged; the GPDC GPU notebook is a backend diagnostic rather than a deployed replacement.\n\n## Editable sources\n\n[Build source](source/build_presentation.mjs) contains the slide text, native SVG diagrams, map structure and offline controls. [Outline](source/outline.json) lists each slide and its sources. Rebuild from the workspace with the installed Node.js executable:\n\n\`\`\`powershell\n& 'C:/Program Files/nodejs/node.exe' Presentations/source/build_presentation.mjs\n\`\`\`\n\nThe script reads saved design and status files only. It does not generate chronology curves, fit causal estimators or modify research data. PDF exports are browser print outputs from the HTML/SVG documents. The HTML contains inline vector graphics and text; it is not a PowerPoint file.\n`);
console.log(JSON.stringify({slides:slides.length,main:21,backup:slides.length-21,sources:outline.sources.length,output:OUT}));
