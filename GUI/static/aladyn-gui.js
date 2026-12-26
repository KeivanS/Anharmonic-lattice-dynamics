const $=id=>document.getElementById(id);
const WORKDIR=document.body.dataset.workdir;let SYS=null,P=null,INFO=null,PAR=null,CUR='structure_params',LOCKS={},PAGE='sys',timer=null,STAT=null,LOGTAB='job',GF=null,GCUR='structure_params',inspT=null;
async function api(u,o){try{const r=await fetch(u,o);try{return await r.json()}catch(e){return {ok:false,error:'HTTP '+r.status}}}catch(e){return {ok:false,error:'no answer from the GUI ('+e+')'}}}
const post=(u,b)=>api(u,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(b)});
function esc(s){return String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));}
const q=encodeURIComponent;
// The cards, tabs, wizard steps and page links are buttons (keyboard: Tab, Enter or Space); the chosen one has the
// class 'on'. aria-pressed is kept equal to it for screen readers, whatever part of the script changes the class.
const PRESS='button.opt,button.tab,button.wstep,nav button';
function pressSync(e){if(e.matches&&e.matches(PRESS))e.setAttribute('aria-pressed',e.classList.contains('on')?'true':'false');}
new MutationObserver(ms=>{for(const m of ms){if(m.type==='attributes')pressSync(m.target);
  else for(const n of m.addedNodes)if(n.querySelectorAll){pressSync(n);n.querySelectorAll(PRESS).forEach(pressSync);}}})
 .observe(document.body,{subtree:true,childList:true,attributes:true,attributeFilter:['class']});
document.querySelectorAll(PRESS).forEach(pressSync);
function radio(name,v){const e=document.querySelector(`input[name="${name}"][value="${v}"]`);if(e)e.checked=true;}
function radioVal(name){const e=document.querySelector(`input[name="${name}"]:checked`);return e?e.value:'';}

function go(p){PAGE=p;for(const k of ['sys','calc','prog']){$('p-'+k).classList.toggle('on',k===p);$('n-'+k).classList.toggle('on',k===p);}
 if(p==='prog'){refresh();if(SF)sfOpen(SF.task);} if(p==='calc')runInfo(); window.scrollTo(0,0);}

// ───── page 1
const HF=['account','partition','nodes','ntasks_per_node','time','time_thermacond','mem','mpi_cmd','vasp_exec','tcond_exec','lobster_exec','python','modules','extra_sbatch'];
const YF=['vasp_exec','mpi_launch','ranks','tcond_x','lobster_x','potcar_dir','focex_x','sc_snaps_x','read_outcar_x','viewer_x','submit'];
function setMode(m){SYS.system.mode=m;$('o-workstation').classList.toggle('on',m==='workstation');$('o-slurm').classList.toggle('on',m==='slurm');
 $('c-ws').style.display=m==='workstation'?'':'none';$('c-slurm').style.display=m==='slurm'?'':'none';}
function fillSystem(j){SYS=j;const s=j.system;setMode(s.mode);
 for(const k of YF)$('y_'+k).value=s[k]??'';for(const k of HF)$('h_'+k).value=s.slurm[k]??'';
 $('y_vasp_version').value=s.vasp_version||'';$('y_vasp_version2').value=s.vasp_version||'';$('y_cores').textContent=j.cores;
 $('y_sbatch').textContent=j.sbatch?'sbatch is here: this GUI runs on the cluster, so it submits the jobs itself and goes on when they are done.':
  'No sbatch here: each stage becomes a bundle (.tar.gz) to copy to the cluster, run with ./submit_all.sh, and import back. To have the GUI submit and follow the jobs itself, start it on the cluster (ssh -L 5070:localhost:5070 you@cluster, then aladyn-gui there).';
 $('y_checks').innerHTML=j.checks.map(c=>`<div class="${c.ok===true?'y':c.ok===false?'n':'q'}">${c.ok===true?'✓':c.ok===false?'✗':'·'} <b>${esc(c.name)}</b> — ${esc(c.detail)}</div>`).join('');
 $('y_file').textContent=(j.saved?'saved in ':'not saved yet; will be saved in ')+j.file;
 $('y_info').textContent={here:'Runs on this computer.',submit:'Jobs are submitted from here.',bundle:'Bundles for the cluster.'}[j.run_mode];}
function sysPayload(){const s={mode:SYS.system.mode,slurm:{}};for(const k of YF)s[k]=$('y_'+k).value;for(const k of HF)s.slurm[k]=$('h_'+k).value;
 s.vasp_version=s.mode==='workstation'?$('y_vasp_version').value:$('y_vasp_version2').value;return s;}
async function saveSystem(next){$('y_err').textContent='';const j=await post('/api/system',sysPayload());if(!j.ok){$('y_err').textContent=j.error;return;}
 fillSystem(j);if(next)go('calc');}

// ───── page 2
async function projects(sel){const j=await api('/api/projects');$('plist').innerHTML='<option value="">— a new project —</option>'+
 j.projects.map(p=>`<option value="${esc(p.path)}">${esc(p.name)}</option>`).join('');$('plist').value=sel||P||'';}
let BR={};
async function browse(path){$('br_box').style.display='';const j=await api('/api/browse'+(path?'?path='+q(path):''));
 if(!j.ok){$('br_msg').textContent=j.error;return;}BR=j;$('br_path').value=j.path;
 $('br_msg').textContent='Projects are marked ▶: click one to open it; click a folder to look inside. You can also type a path.';
 $('br_list').innerHTML=(j.project?'<div><a href="#" onclick="brPick(-1);return false"><b>▶ open this folder (a project)</b></a></div>':'')+
  (j.dirs.map((d,i)=>`<div><a href="#" onclick="brPick(${i});return false">${d.project?'<b>▶ '+esc(d.name)+'</b> (project)':'📁 '+esc(d.name)}</a></div>`).join('')||'<span class="muted">no sub-folders</span>');}
async function brPick(i){const d=i<0?{path:BR.path,project:true}:BR.dirs[i];if(!d.project){browse(d.path);return;}
 $('br_box').style.display='none';await openProject(d.path);await projects(P);}
function newFromThis(){const s=getSettings();const pos=$('s_poscar').value;P=null;PAR=null;LOCKS={};s.name='';
 setSettings(s);$('s_snapshots').value=s.snapshots;$('s_snapshots').dataset.user=1;eqHint();$('s_poscar').value=pos;$('c_notes').innerHTML='<p class="note">A new project with the settings and POSCAR of the one that was open: give it a name (and a folder), change what you need, then Save.</p>';
 showFiles();applyLocks();$('hdrproj').textContent='';$('s_name').disabled=false;$('s_folder').disabled=false;delete $('s_folder').dataset.user;folderUi();
 $('plist').value='';$('b_newfrom').style.display='none';inspect();}
function pickProject(){const v=$('plist').value;if(v)openProject(v);else newProject();}
function newProject(){P=null;PAR=null;INFO=null;LOCKS={};setSettings(SYS.defaults);$('s_poscar').value='';$('s_info').textContent='The structure is read as you paste it.';
 $('c_notes').innerHTML=$('w_notes').innerHTML='';showFiles();applyLocks();scOptions();$('hdrproj').textContent='';$('s_name').disabled=false;
 $('s_folder').disabled=false;delete $('s_folder').dataset.user;folderUi();$('b_newfrom').style.display='none';WSTEP=1;wShow();}
function folderUi(){if(P||$('s_folder').dataset.user)return;const n=$('s_name').value.trim().replace(/[^A-Za-z0-9_.-]+/g,'_').replace(/^[._]+|[._]+$/g,'');
 $('s_folder').value=n?WORKDIR+'/'+n:'';}
async function openProject(path){const j=await api('/api/project?project='+q(path));if(!j.ok){$('c_err').textContent=j.error;return;}
 P=j.project;$('hdrproj').textContent='project: '+j.name;$('plist').value=P;INFO=j.info;LOCKS=j.locks;setSettings(j.settings);$('s_poscar').value=j.poscar;
 $('s_snapshots').dataset.user=1;showInfo();scOptions(j.settings.supercell);PAR=j.params;showFiles(j.notes);fillDefaults();
 $('tc_text').value=j.tc?j.tc.text:'';$('tc_src').textContent=j.tc?j.tc.source:'';
 $('s_name').disabled=true;$('s_folder').value=P;$('s_folder').disabled=true;$('b_newfrom').style.display='';applyLocks();eqHint();}
function setSettings(s){$('s_name').value=s.name||'';$('s_relaxed').checked=!!s.relaxed;$('s_exact_kmesh').checked=s.exact_kmesh!==false;$('s_functional').value=s.functional;$('s_accuracy').value=s.accuracy;
 if(s.kmesh==='coarse'||s.kmesh==='fine'){$('s_kmesh').value=s.kmesh;$('s_kmesh_c').value='';}else{$('s_kmesh').value='custom';$('s_kmesh_c').value=s.kmesh;} kmeshUi();
 for(const x of document.querySelectorAll('input[name=el]'))x.checked=(s.electronic||'').split(' ').includes(x.value);
 radio('born',s.born);for(const k of ['incar_all','incar_relax','incar_scf','incar_dfpt','incar_snaps','kpoints_snaps','extra'])$('s_'+k).value=s[k]||'';
 if(['incar_all','incar_relax','incar_scf','incar_dfpt'].some(k=>s[k]))$('d_incar').open=true;if(s.incar_snaps||s.kpoints_snaps)$('d_sc').open=true;
 const D=SYS.defaults;$('d_fxadv').open=LAYOUT==='all'||!!(s.incar_snaps||s.kpoints_snaps)||s.exact_kmesh===false||
  ['ranks','range','fc2range','disp_mode','disp_target','temperature'].some(k=>String(s[k])!==String(D[k]));
 setJob(s.job);$('s_snapshots').value=s.snapshots;delete $('s_snapshots').dataset.user;$('s_ranks').value=s.ranks;$('s_range').value=s.range;$('s_fc2range').value=s.fc2range;
 radio('disp_mode',s.disp_mode);$('s_disp_target').value=s.disp_target;$('s_temperature').value=s.temperature;
 radio('tc_job',String(s.tc_job));$('s_tc_mesh').value=s.tc_mesh||'';$('s_tc_T').value=s.tc_T||'';tcSolverUi(s.tc_solver||'0');
 for(const id of ['s_kpoints_snaps','s_tc_mesh','s_tc_T']){delete $(id).dataset.auto;delete $(id).dataset.send;}
 scOptions(s.supercell);fnote();pvRefresh();}
function getSettings(){const km=$('s_kmesh').value==='custom'?$('s_kmesh_c').value:$('s_kmesh').value;
 const sc=$('s_supercell').value==='custom'?$('s_supercell_c').value:$('s_supercell').value;
 return {name:$('s_name').value,relaxed:$('s_relaxed').checked,exact_kmesh:$('s_exact_kmesh').checked,functional:$('s_functional').value,accuracy:$('s_accuracy').value,kmesh:km,born:radioVal('born'),
  incar_all:$('s_incar_all').value,incar_relax:$('s_incar_relax').value,incar_scf:$('s_incar_scf').value,incar_dfpt:$('s_incar_dfpt').value,
  incar_snaps:$('s_incar_snaps').value,kpoints_snaps:sendVal('s_kpoints_snaps'),job:JOB,supercell:sc,snapshots:$('s_snapshots').value,
  disp_mode:radioVal('disp_mode'),disp_target:$('s_disp_target').value,temperature:$('s_temperature').value,ranks:$('s_ranks').value,range:$('s_range').value,
  fc2range:$('s_fc2range').value,tc_job:radioVal('tc_job')||3,tc_mesh:sendVal('s_tc_mesh'),tc_T:sendVal('s_tc_T'),tc_solver:radioVal('tc_job')==='1'||$('s_tc_solver').value==='0'?'':$('s_tc_solver').value,
  electronic:[...document.querySelectorAll('input[name=el]:checked')].map(x=>x.value).join(' '),extra:$('s_extra').value};}
function elNote(){const el=[...document.querySelectorAll('input[name=el]:checked')].map(x=>x.value),f=$('s_functional').value;let t='';
 if(f==='HSE06'&&el.some(x=>x!=='elf'))t='HSE06: bands, DOS and LOBSTER are not run (non-self-consistent runs do not work with a hybrid functional); ELF is. ';
 if(JOB==='dft'&&!el.length)t+='DFT only without electronic-structure steps: the run stops after the SCF and DFPT.';
 $('s_elnote').textContent=t;}
let JOB='focex_tc';
function setJob(j){JOB=j;for(const k of ['focex','focex_tc','dft'])$('o-'+k).classList.toggle('on',j===k);$('c-tc').style.display=j==='focex_tc'?'':'none';
 $('c-fx').style.display=j==='dft'?'none':'';elNote();
 if(j==='focex_tc'&&$('s_ranks').value==='1 1 0 0 0 0 0 0')$('s_ranks').value='1 1 1 0 0 0 0 0';eqHint();runInfo();wShow();}
// The two layouts of the Calculation page (the same boxes and the same Save): 'wiz' shows one section at a time
// (cards with data-w = step), with Back / Next and a review of the settings as the last step; 'all' shows all of it.
// The choice is kept in the browser (localStorage).
const WNAMES={1:'Project and structure',2:'VASP',3:'What to compute',4:'Supercell and snapshots',5:'Thermal conductivity',6:'Review and start'};
const GOALS={focex:'Phonons and thermodynamic properties (FOCEX)',focex_tc:'Thermal conductivity (FOCEX + THERMACOND)',dft:'Electronic structure only, no phonons (DFT only)'};
let LAYOUT='wiz',WSTEP=1;
function wSteps(){return [1,2,3].concat(JOB==='dft'?[]:[4],JOB==='focex_tc'?[5]:[],[6]);}
function setLayout(l){LAYOUT=l==='all'?'all':'wiz';try{localStorage.setItem('aladyn_layout',LAYOUT);}catch(e){}
 $('p-calc').classList.toggle('wiz',LAYOUT==='wiz');$('ly-wiz').classList.toggle('on',LAYOUT==='wiz');$('ly-all').classList.toggle('on',LAYOUT==='all');if(LAYOUT==='all')$('d_fxadv').open=true;wShow();}
function wShow(){const st=wSteps();if(!st.includes(WSTEP))WSTEP=st.filter(x=>x<WSTEP).pop()||1;const k=st.indexOf(WSTEP);
 document.querySelectorAll('#p-calc [data-w]').forEach(e=>e.classList.toggle('won',Number(e.dataset.w)===WSTEP));
 $('w_bar').innerHTML=st.map((n,i)=>`<button type="button" class="wstep${n===WSTEP?' on':i<k?' done':''}" onclick="wGo(${n})">${i+1} · ${WNAMES[n]}</button>`).join('');
 const wiz=LAYOUT==='wiz',last=k===st.length-1;$('w_back').disabled=k===0;$('w_next').style.display=wiz&&!last?'':'none';
 $('b_start').style.display=wiz&&!last?'none':'';if(wiz&&WSTEP===6)wSum();}
// leaving step 1 for a later one needs a name and a POSCAR that could be read (a new project)
function wCheck(to){if(to>1&&!P){if(!$('s_name').value.trim()||!$('s_poscar').value.trim())return 'Give a name and a POSCAR first.';
  if(!INFO)return 'The POSCAR could not be read: see the message beside it.';}return '';}
function wGo(n){const e=wCheck(n);$('c_err').textContent=e;if(e)n=1;WSTEP=n;wShow();window.scrollTo(0,0);}
function wMove(d){const st=wSteps(),k=st.indexOf(WSTEP)+d;if(k>=0&&k<st.length)wGo(st[k]);}
// The plain summary at the top of the review: which calculations Save and start runs, and where. Counts as the
// agent makes them: N snapshots are N displaced supercells plus the undistorted one (snap_000); with a functional
// other than r2SCAN (no METAGGA tag) one more run with symmetry (sym_000) gives them a starting charge density.
function wPlan(){const s=getSettings(),y=SYS.system,h=y.slurm,L=[],n=parseInt(s.snapshots)||0;
 let el=(s.electronic||'').split(' ').filter(x=>x);if(s.functional==='HSE06')el=el.filter(x=>x==='elf');
 if(!s.relaxed)L.push('1 relaxation of your cell');L.push('1 SCF calculation on the relaxed cell');
 if(s.born==='on')L.push('1 DFPT calculation (Born charges and dielectric constant)');
 else if(s.born==='auto')L.push('1 DFPT calculation (Born charges), only if the SCF shows a band gap');
 if(el.length)L.push(`${el.length} electronic-structure step${el.length>1?'s':''} (${esc(el.join(', '))})`);
 if(s.job!=='dft'){L.push(`${n} displaced-supercell VASP jobs, and 1 on the undistorted supercell`+(ADV&&ADV.natoms?` (${ADV.natoms} atoms each)`:'')+
   (s.functional!=='R2SCAN'&&!/SNAPS_START/i.test(s.extra||'')?', after 1 short run with symmetry that gives them a starting charge density':''));
  L.push('the fit of the force constants and the phonon plots (FOCEX)');}
 if(s.job==='focex_tc')L.push(String(s.tc_job)==='1'?'the phonon linewidths on the band path (THERMACOND)':'the thermal conductivity (THERMACOND)');
 const where={here:`On this computer, one after the other: VASP with ${esc(y.ranks)} MPI rank${Number(y.ranks)===1?'':'s'}.`,
  submit:`As SLURM jobs submitted from here: partition ${esc(h.partition||'—')}`+(h.account?`, account ${esc(h.account)}`:'')+`, ${esc(h.nodes)} node(s) × ${esc(h.ntasks_per_node)} tasks per VASP job. The fit (FOCEX) runs on this computer.`,
  bundle:'On the cluster, by hand: each VASP stage becomes a bundle that you copy there, run and import back. The fit (FOCEX) runs on this computer.'}[SYS.run_mode];
 $('w_plan').innerHTML=`<div class="plan"><b>This will run:</b><ul>${L.map(x=>`<li>${x}</li>`).join('')}</ul>`+
  (Object.keys(LOCKS||{}).length?'Steps that are already done are not run again.<br>':'')+`<b>Where:</b> ${where} <a href="#" onclick="go('sys');return false">change</a></div>`;}
function wSum(){wPlan();const s=getSettings(),a=ADV,i=INFO,x=t=>String(t).replace(/ /g,'x'),
  row=(k,v,st)=>`<tr><td class="muted" style="white-space:nowrap">${k}</td><td>${v}</td><td><a href="#" onclick="wGo(${st});return false">change</a></td></tr>`;
 let h='<table>';
 h+=row('Project',esc(s.name||'—')+' <span class="muted">in '+esc(P||$('s_folder').value||'—')+'</span>',1);
 h+=row('Structure',i?`${esc(i.formula)}, ${i.natoms} atom${i.natoms===1?'':'s'} in the primitive cell, space group ${esc(i.sg)}`:'<span class="err">no POSCAR read yet</span>',1);
 h+=row('VASP',`${esc(s.functional)}, ${esc(s.accuracy)}; k-mesh of relaxation and SCF ${a&&a.N?esc(x(a.N)):esc(s.kmesh)}`+(s.relaxed?'; the relaxation is skipped':'')+
  ([s.incar_all,s.incar_relax,s.incar_scf,s.incar_dfpt].some(t=>t&&t.trim())?'; with your own INCAR tags':''),2);
 h+=row('Born charges',({auto:'from DFPT when the SCF shows a band gap',on:'from DFPT',typed:'typed in dielectric.params',none:'none'})[s.born]||esc(s.born),2);
 if(s.electronic)h+=row('Electronic structure',esc(s.electronic),2);
 h+=row('Goal',GOALS[s.job],3);
 if(s.job!=='dft'){
  h+=row('Supercell',a&&a.sc?esc(a.sc).replace(' A ',' Å '):esc(s.supercell),4);
  h+=row('k-mesh of the supercell runs',a&&a.M?`Γ ${esc(x(a.M))}`+(a.own?' (your KPOINTS)':'')+(a.exact?': exactly the k-points of the primitive mesh':
   ' <span class="note">not exactly the k-points of the primitive mesh: forces and pressure are not guaranteed to agree with the primitive cell; you are asked to confirm at Save</span>'):'—',4);
  h+=row('Snapshots',`${esc(s.snapshots)}`+(a&&a.natoms?` × ${a.natoms} atoms`:'')+`; displacements: `+(s.disp_mode==='temperature'?`temperature ${esc(s.temperature)} K`:`rms ${esc(s.disp_target)} Å`),4);
  h+=row('Force constants',`ranks ${esc(s.ranks)}; shells ${esc(s.range)}`+(Number(s.fc2range)?`; FC2 range ${esc(s.fc2range)}`:''),4);
  if(PAR){const ed=Object.keys(PAR).filter(k=>(k===CUR?$('f_text').value:PAR[k].edit)!==PAR[k].generated);
   if(ed.length)h+=row('FOCEX input files','your own: '+esc(ed.map(k=>k.replace('_params','.params')).join(', ')),4);}}
 if(s.job==='focex_tc')h+=row('Thermal conductivity',({1:'linewidths on the band path',2:'RTA + direct solution',3:'RTA + iterative solution'})[s.tc_job]+
  `; q mesh ${esc($('s_tc_mesh').value||'that of FOCEX')}; temperatures ${esc($('s_tc_T').value||'50 1000 20')} (Tmin Tmax number)`,5);
 if(s.extra&&s.extra.trim())h+=row('Your instruction lines',esc(s.extra.trim().split(/\n/).length+' line(s)'),6);
 h+=row('Runs',esc($('c_run').textContent),6)+'</table>';
 const lk=Object.keys(LOCKS||{}).length;
 h+=`<p class="muted" style="margin-top:8px">`+(lk?'Steps that are done keep their settings (🔒 on the boxes). ':'')+'<b>Save</b> writes the settings; <b>Save and start ▶</b> also starts the run.</p>';
 $('w_sum').innerHTML=h;}
function kmeshUi(){$('s_kmesh_c').style.display=$('s_kmesh').value==='custom'?'':'none';khint();}
function khint(){advise();fillDefaults();}
// ADV: what the server says the agent will do with the k-mesh and the supercell of the page's settings (/api/kmesh_advice):
// the mesh of the relaxation and SCF, the SMALL / LARGE cells, the mesh of the supercell runs, and the warning with the
// recommended strict choice when that mesh has not exactly the k-points of the primitive mesh.
let ADV=null,ADVT=0,ADVN=0;
function advise(){clearTimeout(ADVT);ADVT=setTimeout(advNow,250);}
async function advNow(){const k=++ADVN;if(!P&&!$('s_poscar').value.trim()){ADV=null;$('s_kadv').dataset.err='';advShow();return;}
 const j=await post('/api/kmesh_advice',{project:P,settings:getSettings(),poscar:$('s_poscar').value});if(k!==ADVN)return;
 ADV=j.ok?j.advice:null;$('s_kadv').dataset.err=j.ok?'':(j.error||'');advShow();}
function advShow(){const a=ADV,sel=$('s_supercell'),x=t=>t.replace(/ /g,'x');
 for(const k of ['SMALL','LARGE']){const o=[...sel.options].find(q=>q.value===k),v=a&&a.options&&a.options[k];
  if(o)o.textContent=(k==='SMALL'?'small':'large')+(v&&v.text?': '+v.text.replace(' A ',' Å '):(k==='SMALL'?' (faces ≥ 10 Å, ≤ 100 atoms)':' (faces ≥ 14 Å, ≤ 300 atoms)'));}
 let t='';if(a&&a.N)t=a.fixed?`${x(a.N)}, as used by the relaxation (01_relax/KPOINTS)`:
  a.N0?`${x(a.N0)} for this cell, raised to ${x(a.N)}: the supercell then has a mesh (${x(a.M)}) with exactly the same k-points`:`${x(a.N)} for this cell`;
 $('s_khint').textContent=t;if(a&&a.kpoints)autoFill('s_kpoints_snaps',a.kpoints);
 const w=$('s_kadv');
 if(a&&a.warning)w.innerHTML=`<p class="note" style="color:#b45309;margin:2px 0">${esc(a.warning)}</p>`+
   (a.locked?'':(a.rec&&a.rec.text?`<button class="btn" type="button" onclick="advUse()">Use the recommended</button> <span class="muted">or keep this choice: you are asked to confirm it when you save</span>`:''));
 else if(a&&a.exact)w.innerHTML=`<span class="muted">supercell runs: Γ mesh ${esc(x(a.M))}, exactly the k-points of the mesh ${esc(x(a.N))} of the primitive cell</span>`;
 else w.innerHTML=`<span class="muted">${esc((a&&a.note)||w.dataset.err||'')}</span>`;
 kpHint();eqHint();if(LAYOUT==='wiz'&&WSTEP===6)wSum();}
function advUse(){const r=ADV&&ADV.rec;if(!r)return;const e=$('s_kpoints_snaps');if(!e.disabled){e.value='';delete e.dataset.auto;}
 if(r.supercell){$('s_exact_kmesh').checked=true;$('s_supercell').value=r.named||'SMALL';}scUi();}
// The relaxation, SCF and DFPT inputs, generated by the server from the page's present settings (/api/incar_preview).
// PV[step]: INCAR (with the step's own lines), base (without them), KPOINTS, source, locked. The INCAR box is
// editable: the tags that differ from base become the step's own lines (hidden s_incar_<step>, saved as INCAR_<STEP>).
let PV=null,PVS='relax',pvT=null;
const PV_TRIG=['s_functional','s_accuracy','s_kmesh','s_kmesh_c','s_supercell','s_supercell_c','s_relaxed','s_ranks'];
function pvRefresh(){clearTimeout(pvT);pvT=setTimeout(pvLoad,400);}
async function pvLoad(){const t=$('s_poscar').value.trim();if(!t&&!P){PV=null;$('pv_incar').value='';$('pv_kpoints').value='';$('pv_src').textContent='(appears when the POSCAR is read)';$('pv_mine').textContent='';return;}
 const j=await post('/api/incar_preview',{project:P,settings:getSettings(),poscar:t});
 if(!j.ok){$('pv_src').textContent='(not generated: '+j.error+')';return;}PV=j.steps;pvShow();}
function pvTags(t){const m={};for(const l of (t||'').split('\n')){const x=l.replace(/[!#].*/,'');const i=x.indexOf('=');if(i<0)continue;
 const k=x.slice(0,i).trim().toUpperCase();if(/^[A-Z][A-Z_0-9]*$/.test(k))m[k]=x.slice(i+1).trim().replace(/\s+/g,' ');}return m;}
function pvShow(){if(!PV)return;const v=PV[PVS],e=$('pv_incar');if(document.activeElement!==e)e.value=v.INCAR;e.readOnly=!!v.locked;
 $('pv_kpoints').value=v.KPOINTS;$('pv_src').textContent='('+v.source+')';$('pv_lock').textContent=v.locked?'🔒 '+v.locked:'';pvMine([]);
 $('pv_later').textContent={relax:'',scf:'Shown as a fresh start (ISTART 0, ICHARG 2); when the relaxation kept the cell the SCF reads its CHGCAR and WAVECAR (ISTART 1, ICHARG 1).',
  dfpt:radioVal('born')==='typed'||radioVal('born')==='none'?'Not run with these Born-charge choices (typed or none).':'EFIELD_PEAD is set from the SCF band gap when DFPT starts (half of the Zener limit).'}[PVS];}
function pvMine(gone){const m=$('s_incar_'+PVS).value.trim();
 $('pv_mine').innerHTML=(m?'your lines (kept when the choices above change): <b>'+esc(m.split('\n').join('; '))+'</b>':'as generated')+
  (gone.length?'<br><span class="err">removed: '+esc(gone.join(', '))+' — a generated tag cannot be removed; it comes back. Give it another value instead.</span>':'');}
function pvEdited(){if(!PV||PV[PVS].locked)return;const b=pvTags(PV[PVS].base),e=pvTags($('pv_incar').value),mine=[],gone=[];
 for(const k in e)if(b[k]===undefined||b[k].toUpperCase()!==e[k].toUpperCase())mine.push(`${k} = ${e[k]}`);
 for(const k in b)if(!(k in e))gone.push(k);$('s_incar_'+PVS).value=mine.join('\n');pvMine(gone);}
function pvPick(st){PVS=st;document.querySelectorAll('#pv_tabs .tab').forEach(x=>x.classList.toggle('on',x.id==='pvt-'+st));$('pv_incar').blur();pvShow();}
function pvReset(){if(PV&&PV[PVS].locked)return;$('s_incar_'+PVS).value='';$('pv_incar').blur();pvRefresh();}
document.addEventListener('change',e=>{const x=e.target;if(PV_TRIG.includes(x.id)||x.name==='born')pvRefresh();if(x.id==='s_functional')elNote();});
// A default shown in a box: put in when the box is empty or still holds the previous default. Unless send is set, an
// unchanged default is not saved (the agent makes the same value itself).
function autoFill(id,val,send){const e=$(id);if(e.disabled)return;if(e.value===''||e.value===e.dataset.auto)e.value=val||'';e.dataset.auto=val||'';e.dataset.send=send?1:'';}
function sendVal(id){const e=$(id);return e.value===e.dataset.auto&&!e.dataset.send?'':e.value;}
function latdynLine(n){const t=PAR&&PAR.latdyn_params&&(PAR.latdyn_params.edit||PAR.latdyn_params.text);if(!t)return '';
 const l=t.split('\n')[n-1];return l?l.split('#')[0].trim().split(/\s+/).join(' '):'';}
function fillDefaults(){
 if(P){autoFill('s_tc_mesh',latdynLine(1));autoFill('s_tc_T',latdynLine(6));}
 else{autoFill('s_tc_mesh',INFO&&INFO.tc_mesh||'',true);}
 $('s_tc_meshhint').textContent=P?($('s_tc_mesh').value===$('s_tc_mesh').dataset.auto?'that of FOCEX (latdyn.params line 1)':''):
  (INFO?'about 1000 k-points per atom; denser meshes cost much more (the three-phonon sums grow as the square)':'');kpHint();}
function kpHint(){const e=$('s_kpoints_snaps'),a=ADV;let t='';
 if(e.value&&e.value===e.dataset.auto)t=a&&a.has_exact?'the mesh the supercell runs get: exactly the k-points of the relaxation and SCF mesh; edit it to use your own':
  'the mesh the supercell runs get: the k-spacing of the relaxation and SCF mesh, not the same k-points (see the warning at the supercell); edit it to use your own';
 else if(e.value)t='your own KPOINTS: the whole file'+(a&&a.own&&a.exact===false?'; not the k-points of the primitive mesh: see the warning at the supercell':'');
 $('s_kphint').textContent=t;}
function tcSolverUi(cur){const j=radioVal('tc_job')||'3',e=$('s_tc_solver');cur=cur===undefined?e.value:String(cur);
 const o=j==='2'?[['0','GMRES on the full collision matrix (default)'],['1','SVD of the full collision matrix (slower; a check)']]:
  [['0','iteration (default)'],['2','matrix-free GMRES (converges further, to 1e-8)']];
 e.innerHTML=o.map(([k,t])=>`<option value="${k}">${k}: ${t}</option>`).join('');e.value=o.some(x=>x[0]===cur)?cur:'0';
 $('tc_solver_box').style.display=j==='1'?'none':'';}
function fnote(){const v=SYS&&SYS.vasp_major;$('s_fnote').textContent=$('s_functional').value==='R2SCAN'&&v==='5'?'r2SCAN needs VASP 6 (or 5.4.4 with the r2SCAN patch): VASP 5 runs PBE instead':
 ($('s_functional').value==='R2SCAN'&&!v?'r2SCAN needs VASP 6: give the VASP version on the System page':'');}
// The file chooser is a button, not the bare <input type=file>: a disabled file input (POSCAR locked once the
// relaxation is done or running) ignores clicks without a word. Locked: say why and offer a new project.
function choosePos(){$('s_posnote').innerHTML='';
 if(LOCKS.poscar){$('s_posnote').innerHTML='<p class="note">The POSCAR of this project can no longer change ('+esc(LOCKS.poscar)+
  '). To start from another POSCAR: <button class="btn" type="button" onclick="newProject();choosePos()">New project</button> '+
  '<button class="btn" type="button" onclick="newFromThis();choosePos()">New project with these settings</button></p>';return;}
 $('s_file').click();}
function readPos(){const f=$('s_file').files[0];if(!f)return;$('s_file').value='';f.text().then(t=>{$('s_poscar').value=t;if(!$('s_name').value){$('s_name').value=f.name.replace(/\.(vasp|poscar)$/i,'').replace(/^POSCAR[._-]?/i,'');folderUi();}poscarChanged();});}
function poscarChanged(){clearTimeout(inspT);inspT=setTimeout(inspect,500);}
// Structure viewer (Jmol or VESTA of the System page; it opens on the computer where the GUI runs).
// viewPos: the POSCAR of the Calculation page; viewSnap: a displaced supercell of 03_snaps, or all of them.
async function viewDo(body,note){note.className='muted';note.textContent='opening the viewer…';const j=await post('/api/view',body);
 if(j.ok){note.textContent='opened in the viewer: '+j.opened;}else{note.className='err';note.textContent=j.error;}}
function viewPos(){const t=$('s_poscar').value;if(!t.trim()){$('s_viewnote').className='err';$('s_viewnote').textContent='No POSCAR yet.';return;}
 viewDo({poscar:t,name:$('s_name').value},$('s_viewnote'));}
function viewSnap(all){viewDo({project:P,file:all?'snapshots.xyz':$('g_viewsel').value},$('g_viewnote'));}
async function inspect(){const t=$('s_poscar').value.trim();if(!t){INFO=null;showInfo();return;}
 const j=await post('/api/inspect',{poscar:t,ranks:$('s_ranks').value});if(!j.ok){$('s_info').innerHTML='<span class="err">'+esc(j.error)+'</span>';INFO=null;scOptions();return;}
 INFO=j.info;showInfo();scOptions($('s_supercell').value);pvRefresh();}
function showInfo(){if(!INFO){return;}const i=INFO,l=i.latp;
 $('s_info').innerHTML=`<div class="summary"><b>${esc(i.formula)}</b>, space group <b>${esc(i.sg)}</b><br>${i.natoms} atoms in the primitive cell`+
  (i.natoms!==i.natoms_input?` (your cell: ${i.natoms_input})`:'')+`, ${i.nconv} in the conventional cell<br>a b c = ${l.slice(0,3).join(' ')} Å; ${l.slice(3).join(' ')}°`+
  (i.metal_guess?'<br><span class="note">all elements metallic: choose the fine k-mesh</span>':'')+`</div>`+
  (i.primitive_poscar?`<p class="note" id="s_primwarn" style="color:#b45309"><b>WARNING:</b> this POSCAR (${i.natoms_input} atoms) is not a primitive cell. It is converted to its primitive cell (${i.natoms} atoms), and every step (VASP relaxation, SCF, DFPT, supercells, FOCEX, THERMACOND) uses that cell. The k-mesh and a supercell given as 9 integers are in units of the primitive cell. (Only a cell with initial moments given per atom, MAGMOM, is kept.) The primitive cell:</p><pre id="s_primpos" style="font-size:12.5px;margin:4px 0;overflow:auto">${esc(i.primitive_poscar)}</pre>`:'');}
function scOptions(cur){const sel=$('s_supercell');
 sel.innerHTML='<option value="SMALL">small (faces ≥ 10 Å, ≤ 100 atoms)</option><option value="LARGE">large (faces ≥ 14 Å, ≤ 300 atoms)</option><option value="custom">my own (9 integers)</option>';
 cur=cur||'SMALL';if(cur==='SMALL'||cur==='LARGE')sel.value=cur;else{sel.value='custom';$('s_supercell_c').value=cur;}scUi();}
function scUi(){$('s_supercell_c').style.display=$('s_supercell').value==='custom'?'':'none';eqHint();khint();}
function suggest(n){const r=$('s_ranks').value.split(' ').map(Number);const t=r[3]?30000:r[2]?15000:3000;return Math.max(r[2]?10:5,Math.min(100,Math.ceil(t/(3*n))));}
function eqHint(){const v=ADV&&ADV.natoms;const n=v,m=parseInt($('s_snapshots').value)||0;
 if(v&&!$('s_snapshots').dataset.user&&!LOCKS.snapshots){$('s_snapshots').value=suggest(n);}
 $('s_snhint').textContent=n?`${parseInt($('s_snapshots').value)||0} × ${n} atoms × 3 = ${(3*n*(parseInt($('s_snapshots').value)||0)).toLocaleString()} force components (suggested: ${suggest(n)})`:'';fxRec();}
// The plain recommendation of the supercell step: the small supercell and the suggested number of snapshots; says
// when the page's choices differ from it. The other settings of the step are under "Advanced settings".
function fxRec(){const n=ADV&&ADV.natoms,sc=$('s_supercell').value,m=parseInt($('s_snapshots').value)||0,
  rk={'1 1 0 0 0 0 0 0':'harmonic','1 1 1 0 0 0 0 0':'harmonic and cubic','1 1 1 1 0 0 0 0':'harmonic, cubic and quartic'}[$('s_ranks').value]||'your own choice of';
 let t='<b>Recommended for a first run:</b> the small supercell'+(n?` and ${suggest(n)} snapshots`:' and the suggested number of snapshots')+'.';
 const d=[];if(sc!=='SMALL')d.push(sc==='LARGE'?'the large supercell (more accurate at long range, more expensive)':'your own supercell');
 if(n&&m<suggest(n))d.push(`${m} snapshots, fewer than suggested: the fit may lack data`);else if(n&&m>suggest(n))d.push(`${m} snapshots, more than suggested`);
 t+=d.length?' You have chosen '+d.join(' and ')+'.':(n?' That is what is set.':'');
 t+=` Force constants fitted: ${rk}`+(JOB==='focex_tc'?' (the thermal conductivity needs the cubic ones)':'')+'. Everything else has a default that suits a first run; it is under Advanced settings.';
 $('fx_rec').innerHTML=t;}
function applyLocks(){document.querySelectorAll('[data-f]').forEach(e=>{const f=e.dataset.f;e.disabled=!!LOCKS[f];});
 for(const f of ['poscar','functional','born','incar_all','incar_relax','incar_scf','incar_dfpt','incar_snaps','kpoints_snaps','supercell','snapshots','disp_mode']){const e=$('lk_'+f);if(e)e.textContent=LOCKS[f]?'🔒 '+LOCKS[f]:'';}
 const dft=!!LOCKS.functional;for(const id of ['s_accuracy','s_kmesh','s_kmesh_c'])$(id).disabled=dft;}
function showFiles(notes){if(!PAR){$('f_none').style.display='';$('f_box').style.display='none';return;}$('f_none').style.display='none';$('f_box').style.display='';
 for(const k in PAR)PAR[k].edit=PAR[k].text;$('f_notes').innerHTML=(notes||[]).map(n=>`<p class="note">${esc(n)}</p>`).join('');if((notes||[]).length)$('d_fxadv').open=true;
 $('f_tabs').innerHTML=Object.keys(PAR).map(k=>`<button type="button" class="tab" id="ft-${k}" onclick="pickFile('${k}')">${k.replace('_params','.params')}</button>`).join('');pickFile(CUR,true);}
function pickFile(k,first){if(PAR&&PAR[CUR]&&!first)PAR[CUR].edit=$('f_text').value;CUR=k;document.querySelectorAll('#f_tabs .tab').forEach(e=>e.classList.remove('on'));
 $('ft-'+k).classList.add('on');$('f_text').value=PAR[k].edit;$('f_src').textContent=PAR[k].source;}
function resetFile(){$('f_text').value=PAR[CUR].generated;}
function runInfo(){if(!SYS)return;const s=SYS.system,h=s.slurm;$('c_run').textContent={here:`Runs here: VASP with ${s.ranks} MPI rank${Number(s.ranks)===1?'':'s'} (${s.mpi_launch})${JOB==='dft'?', DFT steps only':', then FOCEX'+(JOB==='focex_tc'?' and THERMACOND':'')}, without stopping.`,
 submit:`Each stage is submitted to SLURM (${h.partition}, ${h.nodes} node × ${h.ntasks_per_node} tasks); the GUI goes on when the jobs are done.`,
 bundle:'Each stage becomes a bundle to run on the cluster and import back.'}[SYS.run_mode]+' (System page)';}
async function save(start){$('c_err').textContent='';const b={project:P,settings:getSettings(),poscar:$('s_poscar').value,folder:P?'':$('s_folder').value,start:!!start};
 if(PAR){PAR[CUR].edit=$('f_text').value;b.params={};for(const k in PAR)if(PAR[k].edit!==PAR[k].text)b.params[k]=PAR[k].edit;}  // only files edited on this page: one loaded before the relaxation/DFPT must not save their old versions
 if(!P&&(!b.settings.name||!b.poscar.trim())){$('c_err').textContent='Give a name and a POSCAR first.';return;}
 $('c_run').textContent=P?'saving ...':'setting up the project (POTCAR, k-mesh, relaxation inputs) ...';
 let j=await post('/api/save',b);
 if(!j.ok&&j.confirm){   // a supercell mesh that has not exactly the k-points of the primitive mesh: run only when confirmed
  if(!confirm(j.confirm+'\n\nOK: save and run it with this k-mesh all the same.\nCancel: go back and choose (the button "Use the recommended" is at the supercell).')){
   $('c_err').textContent='Not saved: choose the recommended supercell and k-mesh, or confirm your own.';$('d_fxadv').open=true;$('d_sc').open=true;runInfo();return;}
  b.confirm_kmesh=true;j=await post('/api/save',b);}
 if(!j.ok){$('c_err').textContent=j.error;runInfo();return;}
 await projects(j.project);await openProject(j.project);$('c_notes').innerHTML=$('w_notes').innerHTML=j.notes.map(n=>`<p class="note">${esc(n)}</p>`).join('');runInfo();wShow();
 if(start)go('prog');}

// ───── page 3
function logTab(k){LOGTAB=k;for(const t of ['job','rep','ins'])$('lt-'+t).classList.toggle('on',t===k);showLog();}
function showLog(){if(!STAT)return;const el=$('g_log');const atEnd=el.scrollTop+el.clientHeight>=el.scrollHeight-20;
 el.textContent=LOGTAB==='job'?((STAT.job.lines||[]).join('\n')+(STAT.job.result?'\n=> '+STAT.job.result:'')||'—'):LOGTAB==='rep'?STAT.report.join('\n'):STAT.instr;
 if(atEnd)el.scrollTop=el.scrollHeight;}
const TITLES={new:'Ready to start',running:'Running',jobs:'Waiting for the cluster jobs',bundle:'Run the bundle on the cluster',waiting:'Inputs ready',failed:'A step failed',stopped:'Stopped',done:'Done'};
async function refresh(){clearTimeout(timer);if(!P){$('g_none').style.display='';$('g_box').style.display='none';return;}
 const j=await api('/api/status?project='+q(P));if(!j.ok){$('g_msg').textContent=j.error;timer=setTimeout(refresh,15000);return;}
 STAT=j;$('g_none').style.display='none';$('g_box').style.display='';$('g_banner').className='banner '+j.phase;$('g_title').textContent=TITLES[j.phase]+' — '+j.name;$('g_text').textContent=j.text;
 const B=[];const b=(a,t,c)=>B.push(`<button class="btn ${c||''}" onclick="act('${a}')">${t}</button>`);
 if(j.phase==='new')b('start','Start ▶','p big');
 if(['stopped','waiting'].includes(j.phase))b('start','Continue ▶','p big');
 if(j.phase==='failed'&&!j.recovery){b('retry','Retry ▶','p big');B.push(`<button class="btn" onclick="go('calc')">Change the settings</button>`);}
 if(j.phase==='running')b('stop','Stop','danger');
 if(j.phase==='jobs'){b('check_jobs','Check now');b('stop','Stop following');b('cancel','Cancel the jobs','danger');}
 if(j.phase==='bundle'&&j.bundle){B.push(`<a class="btn p" href="/api/file?download=1&project=${q(P)}&path=${q(j.bundle)}">Download ${esc(j.bundle.split('/').pop())}</a>`);b('stop','Stop (to change the settings)');}
 if(['new','stopped','waiting','done'].includes(j.phase))B.push(`<button class="btn" onclick="go('calc')">Settings</button>`);
 $('g_btns').innerHTML=B.join('');$('g_imp').style.display=j.phase==='bundle'?'':'none';recShow(j);
 $('g_steps').innerHTML=j.steps.map((s,i)=>`<div class="step ${s.status}"><div class="dot">${['done','provided'].includes(s.status)?'✓':s.status==='failed'?'!':s.status==='skipped'?'–':i+1}</div><div><b>${esc(s.title)}</b> <span class="muted">${s.status==='todo'?'':s.status}</span>${s.files?`<button type="button" class="sa" onclick="sfOpen('${s.task}')">Files</button>`:''}${s.again&&!j.job.running&&j.phase!=='jobs'?`<button type="button" class="sa" onclick="runFrom('${s.task}','${esc(s.title)}')">Run again from here</button>`:''}<small>${esc(s.message||s.what)}</small></div></div>`).join('');
 showLog();$('g_diag').textContent=j.diagnose;fitCard(j);
 const R=[];if(j.sg)R.push(`<tr><td>space group</td><td>${esc(j.sg)}</td></tr>`);if(j.gap!=null)R.push(`<tr><td>band gap (SCF)</td><td>${j.gap.toFixed(3)} eV</td></tr>`);
 R.push(`<tr><td>Born charges</td><td>${j.born?'from DFPT, in dielectric.params':'none'}</td></tr>`);
 const T=[];
 if(j.focex){const f=j.focex;T.push(`<tr><td>FOCEX fit error</td><td>${f.err!=null?f.err.toFixed(3)+' %':'—'}</td></tr><tr><td>equations / unknowns</td><td>${f.eq??'—'} / ${f.unk??'—'}</td></tr><tr><td>highest frequency</td><td>${f.wmax!=null?f.wmax.toFixed(1)+' 1/cm':'—'}</td></tr><tr><td>lowest ω²</td><td>${f.w2min!=null?f.w2min.toFixed(1)+' (1/cm)²'+(f.w2min<-10?' — imaginary modes':''):'—'}</td></tr>`);}
 $('g_verdict').innerHTML=(j.verdict||[]).length?'<div class="verdict">'+j.verdict.map(v=>`<div class="${v.level}">${v.level==='ok'?'✓':'⚠'} <b>${esc(v.text)}</b>${v.detail?`<small>${esc(v.detail)}</small>`:''}</div>`).join('')+'</div>':'';
 const tOpen=$('g_resd')&&$('g_resd').open;
 $('g_res').innerHTML=`<table class="k">${R.join('')}</table>`+(T.length?`<details id="g_resd"${tOpen?' open':''}><summary>Technical details of the fit</summary><table class="k">${T.join('')}</table></details>`:'')+(j.pdfs.length?'<p style="margin-top:8px">Plots: '+j.pdfs.map(f=>`<a href="#" onclick="pdf('${esc(f)}');return false">${esc(f)}</a>`).join(' · ')+'</p>':'');
 $('g_hist').innerHTML=j.snaps&&!$('g_hist').dataset.done?['disp','comp'].map(k=>`<img style="max-width:48%" alt="histogram of the snapshot displacements" src="/api/histogram/${k}?project=${q(P)}">`).join(''):$('g_hist').innerHTML;if(j.snaps)$('g_hist').dataset.done=1;
 const sf=j.snap_files||[];if(sf.length&&$('g_view').dataset.n!=String(sf.length)){$('g_view').dataset.n=sf.length;
  $('g_view').innerHTML='<label for="g_viewsel">Displaced supercells (snapshots)</label><select id="g_viewsel" style="width:auto">'+
   sf.map(f=>`<option value="${esc(f)}">${esc(f)}${f==='poscar_000'?' (undistorted)':''}</option>`).join('')+'</select> '+
   '<button class="btn" type="button" onclick="viewSnap(0)">View in the structure viewer</button> '+
   (j.snaps?'<button class="btn" type="button" onclick="viewSnap(1)" title="snapshots.xyz: every snapshot, a movie in Jmol">View all (snapshots.xyz)</button> ':'')+
   '<span id="g_viewnote" class="muted"></span>';}
 timer=setTimeout(refresh,j.job.running?2500:(j.phase==='jobs'?10000:15000));}
// A failed step: what failed, the likely next step, and the buttons to do it (status().recovery). The panel is
// drawn again only when the failure changes, so that an opened diagnosis stays on the page.
let REC='';
function recShow(j){const r=j.recovery,box=$('g_rec');if(!r){box.style.display='none';box.innerHTML='';REC='';return;}
 const key=P+'|'+r.task+'|'+r.what;if(key===REC)return;REC=key;box.style.display='';
 box.innerHTML=`<div class="rec"><div><h3>What failed</h3><b>${esc(r.title)}</b>\n${esc(r.what)}</div><div><h3>Likely next step</h3>${esc(r.next)}</div>`+
  `<pre id="g_diagout" style="display:none"></pre></div><div style="margin-top:8px"><button class="btn p big" onclick="act('retry')">${esc(r.retry)}</button>`+
  `<button class="btn" onclick="diagnose()">Open diagnostics</button><button class="btn" onclick="go('calc');wGo(${r.wstep})">Go to the settings of this step</button></div>`+
  (r.more?`<details><summary>Technical details</summary><pre style="white-space:pre-wrap;font-size:12.5px">${esc(r.more)}</pre></details>`:'');}
async function diagnose(){if(!P)return;const o=$('g_diagout');o.style.display='';o.textContent='reading the outputs of the failed step ...';
 const j=await post('/api/action',{project:P,action:'diagnose'});o.textContent=j.ok?j.report:j.error;$('g_msg').textContent=j.ok?(j.message||''):'';}
function pdf(f){const v=$('g_pdf');v.style.display='block';v.src='/api/file?project='+q(P)+'&path='+q(f);}
async function act(a){if(!P)return;if(a==='cancel'&&!confirm('Cancel the submitted SLURM jobs (scancel)?'))return;
 $('g_msg').textContent='...';const j=await post('/api/action',{project:P,action:a});$('g_msg').textContent=j.ok?(j.message||''):j.error;if(PAGE!=='prog')go('prog');else refresh();}
async function imp(){const f=$('g_file').files[0];if(!f||!P)return;const fd=new FormData();fd.append('project',P);fd.append('file',f);$('g_msg').textContent='importing ...';
 const j=await api('/api/import',{method:'POST',body:fd});$('g_msg').textContent=j.ok?j.message:j.error;refresh();}
// The input files of one step, as they are in its run folder (/api/stepfiles). SF: {task, files:[{path,label,text,
// edit,mine,note}], cur}. Save marks an edited file as the user's: the agent then runs it as it is and does not write
// it again; "Back to the generated file" gives it back to the agent. FOCEX's five files go through the instruction
// file (the same as on the Calculation page).
let SF=null;
// Other fits of the same data (/api/fits, focex-agent newfit / fit): the list, and the form of a new one. The form is
// not drawn again at every refresh (the name being typed would be lost); the files of a fit are edited in the card of
// the step files (task fit:NAME).
function fitCard(j){$('ft_card').style.display=j.can_fit?'':'none';if(!j.can_fit)return;const run=!j.job.running&&j.phase!=='jobs';
 const pl=f=>f.pdfs.length?`<details style="margin-top:2px"><summary class="muted">${f.pdfs.length} plots</summary>${f.pdfs.map(x=>`<a href="#" onclick="pdf('${esc(x)}');return false">${esc(x)}</a>`).join(' · ')}</details>`:'';
 $('ft_list').innerHTML=j.fits.length?'<table class="k"><tr><td><b>fit</b></td><td><b>FOCEX</b></td><td><b>THERMACOND</b></td><td></td></tr>'+j.fits.map(f=>`<tr><td><b>${esc(f.name)}</b><br><span class="muted">${esc(f.dir)}</span></td>
  <td>${f.focex?(f.focex.ok?`error ${f.focex.err.toFixed(3)} %, ${f.focex.eq} equations / ${f.focex.unk} unknowns, highest ${f.focex.wmax.toFixed(0)} 1/cm, lowest ω² ${f.focex.w2min.toFixed(1)}${f.focex.w2min<-10?' — imaginary modes':''}`:'failed: '+esc(f.focex.why||'')):'not run yet'}${f.when?` <span class="muted">(${esc(f.when)})</span>`:''}${pl(f)}</td>
  <td>${f.tc_dir?esc(f.tc_dir)+'<br><span class="muted">'+(f.tc?esc((f.tc.ok?'':'failed: ')+f.tc.message):'not run yet')+'</span>':'—'}</td>
  <td style="white-space:nowrap"><button type="button" class="sa" onclick="sfOpen('fit:${esc(f.name)}')">Files</button>${run?`<button type="button" class="sa" onclick="fitRun('${esc(f.name)}')">Run ▶</button>`:''}</td></tr>`).join('')+'</table>':'<p class="muted">None yet.</p>';
 const names=['',...j.fits.map(f=>f.name)],sel=$('ft_from');if(sel.dataset.k!==P+'|'+names.join('|')){const v=sel.value;sel.innerHTML=names.map(n=>`<option value="${esc(n)}">${n?'05_focex_'+esc(n):'05_focex (the fit of the steps above)'}</option>`).join('');if(names.includes(v))sel.value=v;sel.dataset.k=P+'|'+names.join('|');}
 if($('ft_tc').dataset.p!==P){$('ft_tc').checked=j.tc_on;$('ft_tc').dataset.p=P;$('ft_msg').textContent='';}}
async function fitNew(){if(!P)return;const j=await post('/api/fits',{project:P,action:'new',name:$('ft_name').value,source:$('ft_from').value,thermacond:$('ft_tc').checked});
 if(!j.ok){$('ft_msg').textContent=j.error;return;}$('ft_name').value='';$('ft_msg').textContent='created '+j.dir+': edit its files below, then run it';await refresh();sfOpen('fit:'+j.name);}
async function fitRun(n){if(!P||!confirm('Run the fit '+n+' on the files of 05_focex_'+n+' as they are?'))return;
 const j=await post('/api/fits',{project:P,action:'run',name:n});$('ft_msg').textContent=j.ok?j.message:j.error;refresh();}
async function sfOpen(task){if(!P)return;const j=await api('/api/stepfiles?project='+q(P)+'&task='+q(task));
 if(!j.ok){$('g_msg').textContent=j.error;return;}sfShow(j,SF&&SF.task===task?SF.cur:0);$('sf_card').scrollIntoView({behavior:'smooth',block:'nearest'});}
function sfShow(j,cur){SF={task:j.task,files:j.files,cur:Math.min(cur||0,Math.max(0,j.files.length-1)),redo:j.redo,fit:j.fit||''};for(const f of SF.files)f.edit=f.text;
 $('sf_card').style.display='';$('sf_title').textContent=j.title;$('sf_notes').innerHTML=(j.notes||[]).map(n=>`<p class="note">${esc(n)}</p>`).join('');
 $('sf_tabs').innerHTML=SF.files.map((f,i)=>`<button type="button" class="tab" id="sft-${i}" onclick="sfPick(${i})">${esc(f.label)}</button>`).join('');
 $('sf_redo').textContent=j.hint||('Running again from this step also runs again: '+j.redo.slice(1).join(', ')+'. Old OUTCARs are kept as OUTCAR.1, ...; nothing is deleted.');$('sf_reset').style.display=j.fit?'none':'';
 const none=!SF.files.length;$('sf_text').style.display=none?'none':'';$('sf_save').disabled=none||j.busy;$('sf_reset').disabled=none||j.busy;$('sf_run').disabled=j.busy;
 $('sf_run').textContent=j.fit?'Save and run this fit ▶':none?'Run again from this step ▶':'Save and run again from this step ▶';
 if(none){$('sf_src').textContent='This step has no input file to edit here.';return;}sfPick(SF.cur,true);}
function sfPick(i,first){if(!first)SF.files[SF.cur].edit=$('sf_text').value;SF.cur=i;document.querySelectorAll('#sf_tabs .tab').forEach((e,k)=>e.classList.toggle('on',k===i));
 const f=SF.files[i];$('sf_text').value=f.edit;$('sf_src').textContent=f.path.includes('/')?f.path+' — '+f.note:f.note;sfEdited();}
function sfEdited(){if(!SF||!SF.files.length)return;const f=SF.files[SF.cur];$('sf_msg').textContent=$('sf_text').value!==f.text?'edited, not saved':'';}
function sfClose(){SF=null;$('sf_card').style.display='none';}
async function sfSave(run){if(!P||!SF)return;const files={};if(SF.files.length){SF.files[SF.cur].edit=$('sf_text').value;for(const f of SF.files)if(f.edit!==f.text)files[f.path]=f.edit;}
 if(!run&&!Object.keys(files).length){$('sf_msg').textContent='no change';return;}
 if(run&&!confirm(SF.fit?'Run the fit '+SF.fit+'?\n\nThis runs: '+SF.redo.join(', ')+'.':'Run again from "'+$('sf_title').textContent+'"?\n\nThese steps are run again: '+SF.redo.join(', ')+'.'))return;
 $('sf_msg').textContent='saving ...';const b={project:P,task:SF.task,files,run};let j=await post('/api/stepfiles',b);
 if(!j.ok&&j.confirm){if(!confirm(j.confirm+'\n\nOK: save this KPOINTS all the same.\nCancel: go back.')){$('sf_msg').textContent='not saved';return;}
  b.confirm_kmesh=true;j=await post('/api/stepfiles',b);}
 if(!j.ok){$('sf_msg').textContent=j.error;return;}sfShow(j,SF.cur);$('sf_msg').textContent=run?'started':'saved';refresh();}
async function sfReset(){if(!P||!SF||!SF.files.length)return;const f=SF.files[SF.cur];
 if(SF.task==='focex'){const j=await api('/api/project?project='+q(P));if(j.ok&&j.params&&j.params[f.path]){$('sf_text').value=j.params[f.path].generated;sfEdited();}return;}
 if(!f.mine){$('sf_msg').textContent='this file is the generated one';return;}
 const j=await post('/api/stepfiles',{project:P,task:SF.task,files:{},reset:[f.path]});if(!j.ok){$('sf_msg').textContent=j.error;return;}
 sfShow(j,SF.cur);$('sf_msg').textContent='the agent writes it again when the step runs';}
async function runFrom(task,title){if(!P)return;const j=await api('/api/stepfiles?project='+q(P)+'&task='+q(task));if(!j.ok){$('g_msg').textContent=j.error;return;}
 if(!confirm('Run again from "'+title+'"?\n\nThese steps are run again: '+j.redo.join(', ')+'.\nOld OUTCARs are kept as OUTCAR.1, ...'))return;
 $('g_msg').textContent='...';const r=await post('/api/action',{project:P,action:'run_from',task});$('g_msg').textContent=r.ok?(r.message||''):r.error;refresh();}
async function cloneProj(){const j=await post('/api/clone',{project:P,name:$('k_name').value,supercell:$('k_supercell').value,snapshots:$('k_snapshots').value,temperature:$('k_temperature').value});
 $('k_msg').textContent=j.ok?' created '+j.project:' '+j.error;if(j.ok){await projects(j.project);await openProject(j.project);go('calc');}}
document.addEventListener('change',e=>{if(e.target.id==='s_functional')fnote();});

(async()=>{const j=await api('/api/system');if(!j.ok){document.body.innerHTML='<p class="err" style="padding:20px">'+esc(j.error)+'</p>';return;}
 fillSystem(j);const pl=await api('/api/projects');await projects(pl.last);if(pl.last)await openProject(pl.last);else newProject();let ly='wiz';try{ly=localStorage.getItem('aladyn_layout')||'wiz';}catch(e){}setLayout(ly);go(j.saved?'calc':'sys');})();
