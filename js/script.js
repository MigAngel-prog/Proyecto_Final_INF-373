// ─── GLOBALS ─────────────────────────────────────────────────────────
let mA='jacobi',mB='all',mC='lagrange',mD='trap',mE='bis',mG='rk4',tabE='te1';
let fMat=null; let charts={};

function selM(grpId,btn,val,varRef){
  document.querySelectorAll('#'+grpId+' .mb').forEach(b=>b.classList.remove('active'));
  btn.classList.add('active');
  if(grpId==='msA') mA=val;
  else if(grpId==='msB') mB=val;
  else if(grpId==='msC') mC=val;
  else if(grpId==='msD') mD=val;
  else if(grpId==='msE') mE=val;
  else if(grpId==='msG') mG=val;
}
const gi=id=>document.getElementById(id);
const gv=id=>+gi(id).value;
function showR(id,html){const e=gi(id);e.innerHTML=html;e.classList.add('show');}
function showI(id,txt){gi(id).classList.add('show');gi(id+'t').textContent=txt;}
function mkChart(cid,wid,cfg){
  gi(wid).style.display='block';
  if(charts[cid])charts[cid].destroy();
  charts[cid]=new Chart(gi(cid).getContext('2d'),cfg);
}
function mkTable(tid,wid,hdrs,rows){
  gi(wid).style.display='block';
  gi(tid).innerHTML='<thead><tr>'+hdrs.map(h=>`<th>${h}</th>`).join('')+'</tr></thead>'
    +'<tbody>'+rows.map(r=>'<tr>'+r.map(c=>`<td>${c}</td>`).join('')+'</tr>').join('')+'</tbody>';
}
const CD={
  scales:{x:{grid:{color:'rgba(255,255,255,.04)'},ticks:{color:'#5a6378',font:{family:'Space Mono',size:9}}},
          y:{grid:{color:'rgba(255,255,255,.04)'},ticks:{color:'#5a6378',font:{family:'Space Mono',size:9}}}},
  plugins:{legend:{labels:{color:'#e2e6f0',font:{family:'Space Mono',size:9},boxWidth:10}},
           tooltip:{backgroundColor:'#0f1117',borderColor:'#252830',borderWidth:1,
                    titleFont:{family:'Space Mono',size:10},bodyFont:{family:'Space Mono',size:9}}},
  animation:{duration:500},responsive:true,maintainAspectRatio:false
};

// ─── ÁLGEBRA LINEAL ────────────────────────────────────────────────
function getMat(){return{a:[[gv('a11'),gv('a12'),gv('a13')],[gv('a21'),gv('a22'),gv('a23')],[gv('a31'),gv('a32'),gv('a33')]],b:[gv('b1'),gv('b2'),gv('b3')]};}
function luD(A){const n=A.length,L=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1:0)),U=A.map(r=>[...r]);for(let k=0;k<n;k++) for(let i=k+1;i<n;i++){L[i][k]=U[i][k]/U[k][k];for(let j=k;j<n;j++) U[i][j]-=L[i][k]*U[k][j];}return{L,U};}
function fwS(L,b){const n=L.length,y=new Array(n).fill(0);for(let i=0;i<n;i++){y[i]=b[i];for(let j=0;j<i;j++) y[i]-=L[i][j]*y[j];y[i]/=L[i][i];}return y;}
function bkS(U,y){const n=U.length,x=new Array(n).fill(0);for(let i=n-1;i>=0;i--){x[i]=y[i];for(let j=i+1;j<n;j++) x[i]-=U[i][j]*x[j];x[i]/=U[i][i];}return x;}
function sLU(A,b){const{L,U}=luD(A);return bkS(U,fwS(L,b));}
function jacobi(A,b,tol,mit){const n=A.length;let x=new Array(n).fill(0);const it=[];for(let k=0;k<mit;k++){const xn=new Array(n).fill(0);for(let i=0;i<n;i++){let s=b[i];for(let j=0;j<n;j++) if(j!==i)s-=A[i][j]*x[j];xn[i]=s/A[i][i];}const e=Math.max(...xn.map((v,i)=>Math.abs(v-x[i])));it.push({k:k+1,x0:xn[0].toFixed(4),x1:xn[1].toFixed(4),x2:xn[2].toFixed(4),e:e.toExponential(3)});x=xn;if(e<tol)break;}return{x,it};}
function gauss(A,b,tol,mit){const n=A.length;let x=new Array(n).fill(0);const it=[];for(let k=0;k<mit;k++){const xo=[...x];for(let i=0;i<n;i++){let s=b[i];for(let j=0;j<n;j++) if(j!==i)s-=A[i][j]*x[j];x[i]=s/A[i][i];}const e=Math.max(...x.map((v,i)=>Math.abs(v-xo[i])));it.push({k:k+1,x0:x[0].toFixed(4),x1:x[1].toFixed(4),x2:x[2].toFixed(4),e:e.toExponential(3)});if(e<tol)break;}return{x,it};}
function sor(A,b,om,tol,mit){const n=A.length;let x=new Array(n).fill(0);const it=[];for(let k=0;k<mit;k++){const xo=[...x];for(let i=0;i<n;i++){let s=b[i];for(let j=0;j<n;j++) if(j!==i)s-=A[i][j]*x[j];x[i]=(1-om)*x[i]+om*s/A[i][i];}const e=Math.max(...x.map((v,i)=>Math.abs(v-xo[i])));it.push({k:k+1,x0:x[0].toFixed(4),x1:x[1].toFixed(4),x2:x[2].toFixed(4),e:e.toExponential(3)});if(e<tol)break;}return{x,it};}
function cg(A,b,tol,mit){const n=A.length;const mv=M=>M.map(row=>row.reduce((s,v,j)=>s+v*b[j],0));const matvec=(M,v)=>M.map(row=>row.reduce((s,mij,j)=>s+mij*v[j],0));const dot=(u,v)=>u.reduce((s,_,i)=>s+u[i]*v[i],0);let x=new Array(n).fill(0),r=b.map((bi,i)=>bi-matvec(A,x)[i]),p=[...r];const it=[];for(let k=0;k<mit;k++){const Ap=matvec(A,p);const al=dot(r,r)/dot(p,Ap);x=x.map((v,i)=>v+al*p[i]);const rn=r.map((v,i)=>v-al*Ap[i]);const e=Math.sqrt(dot(rn,rn));it.push({k:k+1,x0:x[0].toFixed(4),x1:x[1].toFixed(4),x2:x[2].toFixed(4),e:e.toExponential(3)});if(e<tol)break;const be=dot(rn,rn)/dot(r,r);p=rn.map((v,i)=>v+be*p[i]);r=rn;}return{x,it};}

// ─── ESCENARIO A ─────────────────────────────────────────────────
const ZONAS=['El Alto/Norte','Miraflores/Centro','Calacoto/Sur'];
function solveA(){
  const{a:A,b}=getMat();const tol=gv('tolA'),mit=gv('maxA'),om=gv('omega');
  const algoMap={
    lu:'LU: A=L·U → Ly=b (fwd sub) → Ux=y (bk sub)\nSolución directa, sin iteraciones. O(n³) prep, O(n²) por solve.',
    jacobi:'Jacobi: x[k+1][i]=(b[i]-Σⱼ≠ᵢaᵢⱼx[k][j])/aᵢᵢ\nConverge si A diagonalmente dominante.',
    gauss:'Gauss-Seidel: usa valores actualizados inmediatamente.\nConverge ~2× más rápido que Jacobi.',
    sor:`SOR(ω=${om}): x[i]=(1-ω)x[i]+ω·x_GS[i]\nω>1: sobrerelaxación (acelera convergencia).`,
    cg:'Grad. Conjugado: minimiza f(x)=½xᵀAx-bᵀx.\nConverge en ≤n pasos (aritmética exacta).'
  };
  gi('algoA').textContent=algoMap[mA]||'';
  let res;
  if(mA==='lu') res={x:sLU(A,b),it:[]};
  else if(mA==='jacobi') res=jacobi(A,b,tol,mit);
  else if(mA==='gauss') res=gauss(A,b,tol,mit);
  else if(mA==='sor') res=sor(A,b,om,tol,mit);
  else res=cg(A,b,tol,mit);
  const x=res.x;
  showR('rA',`<div class="rlbl">DISTRIBUCIÓN ÓPTIMA — Crisis jun 2026 (miles L/día)</div>
    ${x.map((v,i)=>`<div class="rval">${v.toFixed(2)} mil L/día → ${ZONAS[i]}</div>`).join('')}
    <div style="color:var(--muted);font-size:.7rem;margin-top:.4rem;">Método: <span style="color:var(--accent)">${mA.toUpperCase()}</span>${res.it.length?` | Iters: <span style="color:var(--accent)">${res.it.length}</span>`:''}</div>`);
  if(res.it.length){
    mkTable('tbA','twA',['Iter','x₁ El Alto','x₂ Centro','x₃ Sur','Error'],res.it.slice(0,25).map(r=>[r.k,r.x0,r.x1,r.x2,r.e]));
    mkChart('chA','cwA',{type:'line',data:{labels:res.it.map(r=>r.k),datasets:[{label:'Error de convergencia',data:res.it.map(r=>parseFloat(r.e)),borderColor:'#f5a623',backgroundColor:'rgba(245,166,35,.1)',tension:.3,pointRadius:2}]},options:{...CD,scales:{...CD.scales,y:{...CD.scales.y,type:'logarithmic'}}}});
  } else {
    mkChart('chA','cwA',{type:'bar',data:{labels:ZONAS,datasets:[{label:'Miles de litros/día',data:x,backgroundColor:['#f5a623','#4e9eff','#00c896']}]},options:CD});
  }
  gi('agA').style.display='grid';
  gi('agA').innerHTML=[['Total distribuido',x.reduce((s,v)=>s+v,0).toFixed(1)+' mil L/día'],['Zona más abastecida',ZONAS[x.indexOf(Math.max(...x))]],['Zona más crítica',ZONAS[x.indexOf(Math.min(...x))]],['Demanda vs oferta',(x.reduce((s,v)=>s+v,0)/[gv('b1'),gv('b2'),gv('b3')].reduce((s,v)=>s+v,0)*100).toFixed(1)+'% cubierta']].map(([q,a])=>`<div class="acard"><div class="aq">${q}</div><div class="av">${a}</div></div>`).join('');
  showI('intA',`Con ${mA.toUpperCase()}, la distribución óptima durante la crisis es: ${x.map((v,i)=>`${ZONAS[i]}: ${v.toFixed(1)} miles L/día`).join(', ')}. La zona más crítica es ${ZONAS[x.indexOf(Math.min(...x))]} con menor asignación. Con 21 puntos de bloqueo en La Paz (jun 2026) y 1.200 cisternas varadas, la capacidad real de distribución cayó al mínimo histórico.`);
}
function bloqueoA(){
  const{a:A,b}=getMat();const Ab=A.map(r=>[...r]);
  Ab[0][0]*=0.15; // Senkata→El Alto al 15% (bloqueo autopista jun 2026)
  const xO=sLU(A,b),xB=sLU(Ab,b);
  showR('rA',`<div class="rlbl" style="color:var(--red)">⚠ BLOQUEO AUTOPISTA LA PAZ–EL ALTO — Jun 2026 · Senkata→El Alto al 15%</div>
    <div style="display:grid;grid-template-columns:1fr 1fr;gap:.9rem;margin-top:.6rem;">
      <div><div style="color:var(--green);font-size:.68rem;margin-bottom:.25rem;">Sin bloqueo</div>${xO.map((v,i)=>`<div class="rval" style="font-size:.85rem;">${ZONAS[i].split('/')[0]}: ${v.toFixed(2)} miles L</div>`).join('')}</div>
      <div><div style="color:var(--red);font-size:.68rem;margin-bottom:.25rem;">Con bloqueo (jun 2026)</div>${xB.map((v,i)=>`<div class="rval" style="font-size:.85rem;color:var(--red);">${ZONAS[i].split('/')[0]}: ${v.toFixed(2)} miles L</div>`).join('')}</div>
    </div>
    <div style="margin-top:.6rem;color:var(--accent);font-size:.7rem;">Variación: ${xB.map((v,i)=>`${['ZN','ZC','ZS'][i]}: ${((v-xO[i])/Math.abs(xO[i])*100).toFixed(1)}%`).join(' | ')}</div>`);
  mkChart('chA','cwA',{type:'bar',data:{labels:ZONAS,datasets:[{label:'Sin bloqueo (miles L/día)',data:xO,backgroundColor:'rgba(245,166,35,.7)'},{label:'Con bloqueo jun 2026 (miles L/día)',data:xB,backgroundColor:'rgba(232,69,69,.7)'}]},options:CD});
}

// ─── ESCENARIO B ─────────────────────────────────────────────────
function runODE(R0,entNorm,entBloq,cons,panico,diaB,dias,h,met){
  const n=Math.ceil(dias/h);const ts=[],Rs=[];let R=R0;
  const consEf=cons*panico;
  const f=(t,R)=>{const ent=t<diaB?entNorm:entBloq;return ent-consEf;};
  for(let i=0;i<=n;i++){const t=i*h;ts.push(+t.toFixed(2));Rs.push(+Math.max(0,R).toFixed(0));
    if(met==='euler') R+=h*f(t,R);
    else if(met==='heun'){const k1=f(t,R),k2=f(t+h,R+h*k1);R+=h*(k1+k2)/2;}
    else{const k1=f(t,R),k2=f(t+h/2,R+h/2*k1),k3=f(t+h/2,R+h/2*k2),k4=f(t+h,R+h*k3);R+=h*(k1+2*k2+2*k3+k4)/6;}
    if(R<0)R=0;
  }
  return{ts,Rs};
}
function solveB(){
  const R0=gv('R0'),eN=gv('entNorm'),eB=gv('entBloqueo'),cB=gv('consBase'),pan=gv('panico'),dB=gv('diaBloqueo'),dias=gv('diasB'),h=gv('hB'),crit=gv('critB');
  const cols={euler:'#f5a623',heun:'#4e9eff',rk4:'#00c896'};
  const mets=mB==='all'?['euler','heun','rk4']:[mB];
  const dsets=[];const crits={};
  mets.forEach(m=>{
    const{ts,Rs}=runODE(R0,eN,eB,cB,pan,dB,dias,h,m);
    dsets.push({label:m.toUpperCase(),data:Rs,borderColor:cols[m],backgroundColor:'transparent',tension:.3,pointRadius:0,borderWidth:2});
    const ci=Rs.findIndex(v=>v<=crit);crits[m]=ci>=0?ts[ci].toFixed(1):'No alcanza';
  });
  const ref=mets[0];const{ts,Rs}=runODE(R0,eN,eB,cB,pan,dB,dias,h,ref);
  const deficit=(cB*pan)>eB;
  showR('rB',`<div class="rlbl">RESERVAS SENKATA — Con bloqueo desde día ${dB}</div>
    <div class="rval" style="color:${deficit?'var(--red)':'var(--green)'};">${deficit?`⚠ Déficit post-bloqueo: ${(cB*pan-eB).toLocaleString()} L/día`:`✓ Superávit: ${(eB-cB*pan).toLocaleString()} L/día`}</div>
    <div style="font-size:.72rem;margin-top:.4rem;display:grid;gap:.22rem;">
      <div>Consumo efectivo: <span style="color:var(--accent)">${(cB*pan).toLocaleString()} L/día</span> (factor pánico ×${pan})</div>
      <div>Entrada antes del bloqueo (día 0–${dB}): <span style="color:var(--green)">${eN.toLocaleString()} L/día</span></div>
      <div>Entrada con bloqueo (día ${dB}+): <span style="color:var(--red)">${eB.toLocaleString()} L/día</span></div>
      <div style="color:var(--red);">Nivel crítico (${crit.toLocaleString()} L): ${mets.map(m=>`${m.toUpperCase()}: día ${crits[m]}`).join(' | ')}</div>
    </div>`);
  const critLine={label:`Nivel crítico (${crit.toLocaleString()} L)`,data:new Array(Rs.length).fill(crit),borderColor:'#e84545',borderDash:[5,5],backgroundColor:'transparent',pointRadius:0,borderWidth:1.5};
  const blqLine={label:`Inicio bloqueo (día ${dB})`,data:ts.map(t=>t>=dB?Rs[ts.indexOf(t)]||null:null),borderColor:'rgba(255,100,100,.0)',backgroundColor:'transparent',pointRadius:0};
  mkChart('chB','cwB',{type:'line',data:{labels:ts.map(t=>t.toFixed(0)),datasets:[...dsets,critLine]},options:{...CD,plugins:{...CD.plugins,title:{display:true,text:`Reservas Senkata (L) — Bloqueo desde día ${dB}`,color:'#5a6378',font:{family:'Space Mono',size:10}}}}});
  const step=Math.max(1,Math.floor(ts.length/20));
  mkTable('tbB','twB',['Día','Reserva (L)','Entrada (L/día)','Estado'],ts.filter((_,i)=>i%step===0).map((_,i2)=>{const idx=i2*step;const t=ts[idx];const v=Rs[idx];const ent=t<dB?eN:eB;return[t,v.toLocaleString(),ent.toLocaleString(),v<=crit?'⚠ CRÍTICO':v<=crit*3?'⚠ Alerta':'Normal'];}));
  showI('intB',`Con el bloqueo comenzando en el día ${dB} (como en mayo 2026), la entrada de combustible cae de ${eN.toLocaleString()} a ${eB.toLocaleString()} L/día. ${deficit?`La reserva entra en nivel crítico (${crit.toLocaleString()} L) en el día ${crits[ref]} según ${ref.toUpperCase()}. Esto reproduce la crisis real: en menos de 2 semanas de bloqueo total, La Paz queda sin combustible.`:`La reserva se mantiene en escenario normal.`} RK4 es el método más preciso (error O(h⁵) vs O(h) de Euler).`);
}

// ─── ESCENARIO C ─────────────────────────────────────────────────
// Mes 1 = Ene 2025, Mes 18 = Jun 2026
const PRODUCTOS={
  tomate:{label:'Tomate (Bs/libra) — Mercado Rodríguez La Paz 2025–2026',xs:[1,3,6,9,12,14,16,17,18],ys:[3,3.2,3.5,3.8,4.2,5,8,12,15]},
  carne:{label:'Carne de res pulpa (Bs/kg) — La Paz 2025–2026',xs:[1,3,6,9,12,14,16,17,18],ys:[55,58,60,65,70,75,80,90,100]},
  papa:{label:'Papa (Bs/arroba) — Mercado Rodríguez La Paz 2025–2026',xs:[1,3,6,9,12,14,16,17,18],ys:[38,40,43,46,50,52,53,23,25]},
  aceite:{label:'Aceite comestible (Bs/litro) — La Paz 2025–2026',xs:[1,3,6,9,12,14,16,17,18],ys:[14,16,22,30,38,40,30,25,28]},
  canasta:{label:'Canasta básica (Bs/semana, 5 personas) — La Paz 2025–2026',xs:[1,3,6,9,12,14,16,17,18],ys:[314,330,358,390,424,450,500,560,620]}
};
let curProd='tomate';
function buildPriceInputs(prod){
  curProd=prod;const d=PRODUCTOS[prod];gi('pLabel').textContent=d.label;
  const monthNames=['Ene-25','Feb-25','Mar-25','Abr-25','May-25','Jun-25','Jul-25','Ago-25','Sep-25','Oct-25','Nov-25','Dic-25','Ene-26','Feb-26','Mar-26','Abr-26','May-26','Jun-26'];
  gi('priceInputs').innerHTML=d.xs.map((x,i)=>`<div class="fg"><label>${monthNames[x-1]}</label><input type="number" class="px" value="${x}" style="display:none"><input type="number" class="py" value="${d.ys[i]}"></div>`).join('');
}
function loadP(prod){buildPriceInputs(prod);}
function getPriceData(){return{xs:[...document.querySelectorAll('.px')].map(e=>+e.value),ys:[...document.querySelectorAll('.py')].map(e=>+e.value)};}
function lagrange(xs,ys,x){let p=0;for(let i=0;i<xs.length;i++){let L=1;for(let j=0;j<xs.length;j++) if(j!==i) L*=(x-xs[j])/(xs[i]-xs[j]);p+=ys[i]*L;}return p;}
function newtonDD(xs,ys){const n=xs.length,d=ys.map(v=>[v]);for(let j=1;j<n;j++) for(let i=0;i<n-j;i++) d[i].push((d[i+1][j-1]-d[i][j-1])/(xs[i+j]-xs[i]));return d.map(r=>r[r.length-1]);}
function evalN(xs,c,x){let p=c[c.length-1];for(let i=c.length-2;i>=0;i--) p=p*(x-xs[i])+c[i];return p;}
function splineEval(xs,ys,x){
  const n=xs.length-1,h=xs.map((_,i)=>i<n?xs[i+1]-xs[i]:0).slice(0,n);
  const alpha=new Array(n).fill(0);for(let i=1;i<n;i++) alpha[i]=3/h[i]*(ys[i+1]-ys[i])-3/h[i-1]*(ys[i]-ys[i-1]);
  const l=new Array(n+1).fill(1),mu=new Array(n+1).fill(0),z=new Array(n+1).fill(0);
  for(let i=1;i<n;i++){l[i]=2*(xs[i+1]-xs[i-1])-h[i-1]*mu[i-1];mu[i]=h[i]/l[i];z[i]=(alpha[i]-h[i-1]*z[i-1])/l[i];}
  const c=new Array(n+1).fill(0),b2=new Array(n).fill(0),d2=new Array(n).fill(0);
  for(let j=n-1;j>=0;j--){c[j]=z[j]-mu[j]*c[j+1];b2[j]=(ys[j+1]-ys[j])/h[j]-h[j]*(c[j+1]+2*c[j])/3;d2[j]=(c[j+1]-c[j])/(3*h[j]);}
  let idx=n-1;for(let i=0;i<n-1;i++) if(x>=xs[i]&&x<xs[i+1]){idx=i;break;}
  const dx=x-xs[idx];return ys[idx]+b2[idx]*dx+c[idx]*dx*dx+d2[idx]*dx*dx*dx;
}
function solveC(){
  const{xs,ys}=getPriceData();const qm=gv('queryM');
  const nc=newtonDD(xs,ys);
  const fns={lagrange:x=>lagrange(xs,ys,x),newton:x=>evalN(xs,nc,x),spline:x=>splineEval(xs,ys,x)};
  const mets=mC==='all'?['lagrange','newton','spline']:[mC];
  const cols={lagrange:'#f5a623',newton:'#4e9eff',spline:'#00c896'};
  const nPts=120;const xMin=xs[0],xMax=xs[xs.length-1];
  const xC=Array.from({length:nPts},(_,i)=>xMin+(xMax-xMin)*i/(nPts-1));
  const ests={};mets.forEach(m=>{try{ests[m]=fns[m](qm).toFixed(2);}catch(e){ests[m]='N/A';}});
  const dsets=[{label:'Datos reales verificados',data:xs.map((x,i)=>({x,y:ys[i]})),backgroundColor:'#fff',pointRadius:7,type:'scatter',showLine:false,pointStyle:'circle'}];
  mets.forEach(m=>dsets.push({label:m.charAt(0).toUpperCase()+m.slice(1),data:xC.map(x=>{try{const y=fns[m](x);return{x,y:isFinite(y)?y:null};}catch{return{x,y:null};}}),borderColor:cols[m],backgroundColor:'transparent',tension:.3,pointRadius:0,showLine:true}));
  const monthNames=['Ene-25','Feb-25','Mar-25','Abr-25','May-25','Jun-25','Jul-25','Ago-25','Sep-25','Oct-25','Nov-25','Dic-25','Ene-26','Feb-26','Mar-26','Abr-26','May-26','Jun-26'];
  showR('rC',`<div class="rlbl">PRECIO ESTIMADO — ${monthNames[qm-1]||'Mes '+qm}</div>
    ${mets.map(m=>`<div class="rval" style="color:${cols[m]};">${m.charAt(0).toUpperCase()+m.slice(1)}: ${ests[m]}</div>`).join('')}
    <div style="color:var(--muted);font-size:.7rem;margin-top:.4rem;">Variación período: ${((ys[ys.length-1]-ys[0])/ys[0]*100).toFixed(1)}% (${ys[0]} → ${ys[ys.length-1]})</div>`);
  mkChart('chC','cwC',{type:'scatter',data:{datasets:dsets},options:{...CD,scales:{...CD.scales,x:{...CD.scales.x,title:{display:true,text:'Mes (1=Ene 2025, 18=Jun 2026)',color:'#5a6378'}},y:{...CD.scales.y,title:{display:true,text:'Precio (Bs)',color:'#5a6378'}}}}});
  mkTable('tbC','twC',['Mes','Nombre','Precio real','Precio interpolado'],xs.map((x,i)=>[x,monthNames[x-1],ys[i].toFixed(2),mets.map(m=>{try{return fns[m](x).toFixed(2);}catch{return 'N/A';}}).join(' / ')]));
  const pct=((ys[ys.length-1]-ys[0])/ys[0]*100).toFixed(1);
  showI('intC',`El precio de ${PRODUCTOS[curProd].label.split('(')[0].trim()} subió un ${pct}% entre enero 2025 y junio 2026. En el mes ${qm} (${monthNames[qm-1]||'estimado'}), el precio estimado es ${ests[mets[0]]} Bs. Los splines cúbicos capturan mejor los saltos abruptos causados por los bloqueos de mayo–junio 2026 sin generar oscilaciones espurias como puede ocurrir con Lagrange.`);
}

// ─── ESCENARIO D ─────────────────────────────────────────────────
function solveD(){
  const ing=gv('ingreso'),p0=gv('p0'),pf=gv('pf'),sem=gv('semanas'),n=gv('nD');
  const h=sem/n;
  // Curva no lineal: crece lentamente al principio, se acelera con bloqueos (semana 75+ ≈ may 2026)
  const xs=Array.from({length:n+1},(_,i)=>i*h);
  const fs=xs.map(t=>{
    if(t<=44) return p0+(424.80-p0)*t/44; // hasta jun 2025
    if(t<=70) return 424.80+(500-424.80)*(t-44)/26; // jul 2025 – feb 2026
    return 500+(pf-500)*(t-70)/18; // mar–jun 2026 (gasolinazo + bloqueos)
  });
  const baseG=p0*sem;
  function trap(xs,fs,h){let s=fs[0]+fs[fs.length-1];for(let i=1;i<fs.length-1;i++) s+=2*fs[i];return h*s/2;}
  function s13(xs,fs,h,n){let nn=n%2===0?n:n-1;let s=fs[0]+fs[nn];for(let i=1;i<nn;i++) s+=(i%2===0?2:4)*fs[i];return h*s/3;}
  function s38(xs,fs,h,n){const n3=Math.floor(n/3)*3;let s=fs[0]+fs[n3];for(let i=1;i<n3;i++) s+=(i%3===0?2:3)*fs[i];return 3*h*s/8;}
  const mets=mD==='all'?['trap','s13','s38']:[mD];
  const res={};
  if(mets.includes('trap')) res['Trapecio']=trap(xs,fs,h).toFixed(2);
  if(mets.includes('s13')) res['Simpson 1/3']=s13(xs,fs,h,n).toFixed(2);
  if(mets.includes('s38')) res['Simpson 3/8']=s38(xs,fs,h,n).toFixed(2);
  const gasto=+Object.values(res)[0];const ingresoTotal=ing*sem/4; // ingreso mensual × meses
  const perd=(gasto-baseG).toFixed(2);const pct=(gasto/ingresoTotal*100).toFixed(1);
  showR('rD',`<div class="rlbl">GASTO ACUMULADO — Familia paceña 5 miembros (Ago 2024 – Jun 2026)</div>
    ${Object.entries(res).map(([k,v])=>`<div class="rval">${k}: Bs ${(+v).toLocaleString('es',{minimumFractionDigits:2})}</div>`).join('')}
    <div style="font-size:.72rem;margin-top:.5rem;display:grid;gap:.22rem;">
      <div>Sin alza (precio constante Bs ${p0}): <span style="color:var(--text)">Bs ${baseG.toLocaleString('es',{minimumFractionDigits:0})}</span></div>
      <div>Pérdida acumulada por inflación + bloqueos: <span style="color:var(--red)">Bs ${(+perd).toLocaleString('es',{minimumFractionDigits:0})}</span></div>
      <div>Ingreso total del período: <span style="color:var(--blue)">Bs ${ingresoTotal.toLocaleString('es',{maximumFractionDigits:0})}</span></div>
      <div style="color:${gasto/ingresoTotal>0.7?'var(--red)':'var(--accent)'};">% ingreso destinado a canasta: ${pct}% ${gasto/ingresoTotal>0.7?'⚠ CRÍTICO (>70%)':''}</div>
    </div>`);
  mkChart('chD','cwD',{type:'line',data:{labels:xs.filter((_,i)=>i%4===0).map(t=>t.toFixed(0)),datasets:[
    {label:'Canasta semanal (Bs) — real',data:fs.filter((_,i)=>i%4===0),borderColor:'#f5a623',backgroundColor:'rgba(245,166,35,.08)',tension:.4,pointRadius:0,fill:true},
    {label:`Sin alza (Bs ${p0})`,data:new Array(Math.ceil(xs.length/4)).fill(p0),borderColor:'#5a6378',borderDash:[5,5],backgroundColor:'transparent',pointRadius:0},
    {label:'Marcador bloqueos (may 2026)',data:xs.filter((_,i)=>i%4===0).map(t=>t>=70?fs[Math.round(t/h)*4]||null:null),borderColor:'#e84545',backgroundColor:'transparent',pointRadius:0,tension:.4}
  ]},options:{...CD}});
  const step=Math.max(1,Math.floor(xs.length/18));
  const acum=[];let ac=0;xs.forEach((t,i)=>{if(i>0)ac+=fs[i]*h;acum.push(ac);});
  mkTable('tbD','twD',['Semana','Gasto semanal (Bs)','Gasto acumulado (Bs)','Contexto'],xs.filter((_,i)=>i%step===0).map((_,i2)=>{const idx=i2*step;const t=xs[idx];let ctx=t<44?'Alza gradual 2025':t<70?'Post-gasolinazo':'⚠ Bloqueos 2026';return[idx,fs[idx].toFixed(2),acum[idx].toFixed(0),ctx];}));
  showI('intD',`Una familia paceña gastó Bs ${gasto.toFixed(0)} en alimentos entre agosto 2024 y junio 2026. Sin el alza de precios habría gastado Bs ${baseG.toLocaleString('es',{maximumFractionDigits:0})}: la pérdida acumulada por inflación y bloqueos fue de Bs ${(+perd).toLocaleString('es',{maximumFractionDigits:0})}. Esto representa el ${pct}% del ingreso total del período. El pico más pronunciado ocurre en mayo–junio 2026, cuando los bloqueos multiplicaron los precios hasta ×5 en algunos productos del Mercado Rodríguez.`);
}

// ─── ESCENARIO E ─────────────────────────────────────────────────
function swTabE(b,id){tabE=id;document.querySelectorAll('#ee .tab').forEach(t=>t.classList.remove('active'));b.classList.add('active');document.querySelectorAll('#ee .tc').forEach(t=>t.classList.remove('active'));gi(id).classList.add('active');const def={te1:[0,20],te2:[0,600000],te3:[0,600000]};gi('eA').value=def[id][0];gi('eB').value=def[id][1];}
function getFuncE(){
  if(tabE==='te1'){const p0=gv('e1p0'),tasa=gv('e1tasa')/100,ing=gv('e1ing');return t=>p0*(Math.pow(1+tasa,t*4)-1)/tasa-ing;}
  else if(tabE==='te2'){const c=gv('e2c'),f=gv('e2f');return r=>r-c*f;}
  else{const a=gv('e3a'),N=gv('e3N'),c=gv('e3c'),D=gv('e3D');return M=>a*N*M-c*M*D;}
}
function bisMethod(f,a,b,tol,mit){const it=[];for(let i=0;i<mit;i++){const c=(a+b)/2,fc=f(c),fa=f(a),e=Math.abs(b-a)/2;it.push({i:i+1,a:a.toFixed(5),b:b.toFixed(5),c:c.toFixed(5),fc:fc.toExponential(4),e:e.toExponential(4)});if(e<tol||Math.abs(fc)<1e-12)return{root:c,it};if(fa*fc<0)b=c;else a=c;}return{root:(a+b)/2,it};}
function nrMethod(f,x0,tol,mit){const it=[];let x=x0;for(let i=0;i<mit;i++){const dh=1e-6,fx=f(x),fp=(f(x+dh)-f(x-dh))/(2*dh);if(Math.abs(fp)<1e-15)break;const xn=x-fx/fp,e=Math.abs(xn-x);it.push({i:i+1,x:x.toFixed(5),fx:fx.toExponential(4),fp:fp.toExponential(4),e:e.toExponential(4)});x=xn;if(e<tol)return{root:x,it};}return{root:x,it};}
function secMethod(f,x0,x1,tol,mit){const it=[];let xa=x0,xb=x1;for(let i=0;i<mit;i++){const fa=f(xa),fb=f(xb);if(Math.abs(fb-fa)<1e-15)break;const xc=xb-fb*(xb-xa)/(fb-fa),e=Math.abs(xc-xb);it.push({i:i+1,x0:xa.toFixed(4),x1:xb.toFixed(4),x2:xc.toFixed(4),e:e.toExponential(4)});xa=xb;xb=xc;if(e<tol)return{root:xb,it};}return{root:xb,it};}
function solveE(){
  const a=gv('eA'),b=gv('eB'),tol=gv('eTol'),mit=gv('eMax');const f=getFuncE();
  const mets=mE==='all'?['bis','nr','sec']:[mE];
  const cols={bis:'#f5a623',nr:'#4e9eff',sec:'#00c896'};
  const roots={},iters={};
  mets.forEach(m=>{let r;if(m==='bis')r=bisMethod(f,a,b,tol,mit);else if(m==='nr')r=nrMethod(f,(a+b)/2,tol,mit);else r=secMethod(f,a,(a+b)/2,tol,mit);roots[m]=r.root;iters[m]=r.it;});
  const lbs={te1:'Semana en que gasto familiar = ingreso (crisis 2026)',te2:'L/día mínimos importación para La Paz',te3:'Manifestantes en umbral de masificación irreversible'};
  const mNames={bis:'Bisección',nr:'Newton-Raphson',sec:'Secante'};
  showR('rE',`<div class="rlbl">${lbs[tabE]}</div>
    ${mets.map(m=>`<div class="rval" style="color:${cols[m]};">${mNames[m]}: ${roots[m].toFixed(4)}</div>`).join('')}
    <div style="color:var(--muted);font-size:.7rem;margin-top:.4rem;">Iteraciones: ${mets.map(m=>`${mNames[m]}: ${iters[m].length}`).join(' | ')}</div>`);
  const xp=Array.from({length:200},(_,i)=>a+(b-a)*i/199);
  const yp=xp.map(x=>{try{const v=f(x);return isFinite(v)&&Math.abs(v)<1e10?v:null;}catch{return null;}});
  const dsets=[{label:'f(x)',data:yp.map((y,i)=>({x:xp[i],y})),borderColor:'#4e9eff',backgroundColor:'transparent',pointRadius:0,showLine:true,tension:0},{label:'f(x)=0',data:[{x:a,y:0},{x:b,y:0}],borderColor:'rgba(255,255,255,.2)',borderDash:[4,4],backgroundColor:'transparent',pointRadius:0,showLine:true}];
  mets.forEach(m=>dsets.push({label:`Raíz (${mNames[m]})`,data:[{x:roots[m],y:0}],backgroundColor:cols[m],pointRadius:10,showLine:false,type:'scatter'}));
  mkChart('chE','cwE',{type:'scatter',data:{datasets:dsets},options:CD});
  const m0=mets[0];const hdrs=m0==='bis'?['Iter','a','b','c','f(c)','Error']:m0==='nr'?['Iter','x','f(x)','f\'(x)','Error']:['Iter','x₀','x₁','x₂','Error'];
  mkTable('tbE','twE',hdrs,iters[m0].slice(0,20).map(r=>Object.values(r)));
  const msgs={te1:`La familia paceña agota su ingreso mensual de Bs ${gv('e1ing')} en la semana ${roots[m0].toFixed(1)} (aprox. mes ${(roots[m0]/4).toFixed(1)}). Con una tasa de aumento semanal del ${gv('e1tasa')}% (derivada de los bloqueos de 2026), los ahorros se agotan en pocas semanas.`,te2:`Bolivia necesita garantizar al menos ${roots[m0].toFixed(0)} L/día de importación de diésel para La Paz. Con 1.200 cisternas varadas y Senkata operando al mínimo (jun 2026), esta cifra es inalcanzable sin desbloquear las carreteras.`,te3:`El modelo NMD predice que con ${roots[m0].toFixed(0)} manifestantes activos el conflicto se masifica irreversiblemente. Newton-Raphson converge en ${iters.nr?.length||'—'} iteraciones (cuadrático). Este umbral se cruzó en la primera semana de mayo 2026.`};
  showI('intE',msgs[tabE]);
}

// ─── ESCENARIO F ─────────────────────────────────────────────────
function copiarDeA(){fMat=getMat();showFMat();}
function usarMalCond(){fMat={a:[[5.001,5,5],[5,5.001,5],[5,5,5.001]],b:[85,55,40]};showFMat();}
function showFMat(){if(!fMat)return;const{a,b}=fMat;gi('fMatDisp').textContent='Zonas: El Alto | Centro | Sur | Demanda\n'+a.map((row,i)=>['Senkata','Palmasola','Achocalla'][i]+': ['+row.map(v=>v.toString().padStart(7)).join(', ')+' | '+b[i]+']').join('\n');}
function normInf(A){return Math.max(...A.map(row=>row.reduce((s,v)=>s+Math.abs(v),0)));}
function invMat3(A){const[[a,b,c],[d,e,f],[g,h,k]]=A;const det=a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g);if(Math.abs(det)<1e-15)return null;return[[(e*k-f*h)/det,(c*h-b*k)/det,(b*f-c*e)/det],[(f*g-d*k)/det,(a*k-c*g)/det,(c*d-a*f)/det],[(d*h-e*g)/det,(b*g-a*h)/det,(a*e-b*d)/det]];}
function solveF(){
  if(!fMat)copiarDeA();const{a:A,b}=fMat;const niv=+gi('fNivel').value;
  const Ai=invMat3(A);if(!Ai){showR('rF','<div style="color:var(--red)">Matriz singular</div>');return;}
  const kn=normInf(A)*normInf(Ai);
  const xO=sLU(A,b);
  const niveles=[0.02,0.05,0.15,0.40,0.80];const nlNames=['WhatsApp 2%','Noticias 5%','Marcha 15%','Bloqueo 40%','Cerco 80%'];
  const cambios=niveles.map(p=>{const bP=b.map(v=>v*(1+p));const xP=sLU(A,bP);const dX=xO.map((v,i)=>Math.abs(xP[i]-v));return Math.sqrt(dX.reduce((s,v)=>s+v*v,0))/Math.sqrt(xO.reduce((s,v)=>s+v*v,0))*100;});
  const bPert=b.map(v=>v*(1+niv));const xP=sLU(A,bPert);const dX=xO.map((v,i)=>Math.abs(xP[i]-v));const relX=Math.sqrt(dX.reduce((s,v)=>s+v*v,0))/Math.sqrt(xO.reduce((s,v)=>s+v*v,0));
  showR('rF',`<div class="rlbl">ANÁLISIS DE SENSIBILIDAD — Red La Paz · Rumores y bloqueos 2026</div>
    <div class="rval" style="color:${kn>200?'var(--red)':kn>50?'var(--accent)':'var(--green)'};">κ(A) = ${kn.toFixed(2)} — ${kn>200?'⚠ SISTEMA MUY FRÁGIL':kn>50?'Moderadamente sensible':'Robusto'}</div>
    <div style="font-size:.72rem;margin-top:.45rem;display:grid;gap:.2rem;">
      <div>Nivel rumor: <span style="color:var(--accent)">${(niv*100).toFixed(0)}%</span> (perturbación en demanda b)</div>
      <div>Cambio en distribución x: <span style="color:var(--red)">${(relX*100).toFixed(2)}%</span></div>
      <div>Factor amplificación: <span style="color:var(--red)">${(relX/niv).toFixed(2)}× el nivel del rumor</span></div>
    </div>
    <div style="margin-top:.6rem;font-family:var(--mono);font-size:.68rem;">
      Sin rumor: [${xO.map(v=>v.toFixed(2)).join(', ')}] miles L/día<br>
      Con ${(niv*100).toFixed(0)}% rumor: [${xP.map(v=>v.toFixed(2)).join(', ')}] miles L/día
    </div>`);
  mkChart('chF','cwF',{type:'bar',data:{labels:nlNames,datasets:[{label:'Cambio en distribución (%)',data:cambios,backgroundColor:['#00c896','#f5a623','#f97316','#e84545','#a855f7']}]},options:{...CD,plugins:{...CD.plugins,title:{display:true,text:'Impacto de rumores en red de distribución La Paz — crisis 2026',color:'#5a6378',font:{family:'Space Mono',size:10}}}}});
  mkTable('tbF','twF',['Nivel de rumor','Perturbación','Cambio en x','Factor ×','Contexto real 2026'],niveles.map((p,i)=>{const bP=b.map(v=>v*(1+p));const xP=sLU(A,bP);const dX=xO.map((v,i2)=>Math.abs(xP[i2]-v));const rel=Math.sqrt(dX.reduce((s,v)=>s+v*v,0))/Math.sqrt(xO.reduce((s,v)=>s+v*v,0));return[nlNames[i],(p*100).toFixed(0)+'%',(rel*100).toFixed(2)+'%',(rel/p).toFixed(1)+'×',['WhatsApp local','Erbol/RTVU noticias','Marcha anunciada (1 may)','Bloqueo autopista (14 may)','Cerco a La Paz (2 jun)'][i]];}));
  showI('intF',`Con κ(A)=${kn.toFixed(2)}, ${kn>200?'la red de distribución de La Paz es matemáticamente muy frágil. Esto confirma los eventos reales: el 2 de jun 2026 un "cerco total" (80%) generó que los supermercados vaciaran sus estantes en horas, familias recibieran alimentos por avión, y el combustible se vendiera a Bs 35/L en el mercado negro (precio oficial: Bs 6,96). El factor amplificación explica por qué el sistema colapsa ante perturbaciones que parecerían menores.':kn>50?'el sistema muestra sensibilidad moderada.':'el sistema es robusto.'}`);
}

// ─── ESCENARIO G ─────────────────────────────────────────────────
function runNMD(N0,M0,D0,a,b,c,k,r,dias,h,met){
  const n=Math.ceil(dias/h);const ts=[],Ns=[],Ms=[],Ds=[];let N=N0,M=M0,D=D0;
  const f=(N,M,D)=>[-a*N*M+b*D, a*N*M-c*M*D, k*M-r*D];
  for(let i=0;i<=n;i++){
    ts.push(+(i*h).toFixed(2));Ns.push(+Math.max(0,N).toFixed(0));Ms.push(+Math.max(0,M).toFixed(0));Ds.push(+Math.max(0,D).toFixed(0));
    const y=[N,M,D];
    if(met==='heun'){const f1=f(...y);const y2=y.map((v,i)=>v+h*f1[i]);const f2=f(...y2);[N,M,D]=y.map((v,i)=>v+h*(f1[i]+f2[i])/2);}
    else{const k1=f(...y);const k2=f(...y.map((v,i)=>v+h/2*k1[i]));const k3=f(...y.map((v,i)=>v+h/2*k2[i]));const k4=f(...y.map((v,i)=>v+h*k3[i]));[N,M,D]=y.map((v,i)=>v+h*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6);}
    if(N<0)N=0;if(M<0)M=0;if(D<0)D=0;
  }
  return{ts,Ns,Ms,Ds};
}
const dayLabels=['1-May','8-May','15-May','22-May','29-May','5-Jun','12-Jun','19-Jun','26-Jun'];
function solveG(ov){
  const N0=ov.N0??gv('gN0'),M0=ov.M0??gv('gM0'),D0=ov.D0??gv('gD0');
  const a=gv('gA'),b=gv('gB'),c=ov.c5?gv('gC')*5:(ov.post?gv('gC')*8:gv('gC'));
  const k=gv('gK'),r=gv('gR'),dias=gv('gDias'),h=gv('gH');
  const mets=mG==='all'?['rk4','heun']:[mG];
  const colMap={N:'#4e9eff',M:'#e84545',D:'#00c896'};
  const res=runNMD(N0,M0,D0,a,b,c,k,r,dias,h,mets[0]);
  const dsets=[
    {label:'N — Ciudadanos neutrales',data:res.Ns,borderColor:colMap.N,backgroundColor:'transparent',pointRadius:0,tension:.3},
    {label:'M — Manifestantes activos',data:res.Ms,borderColor:colMap.M,backgroundColor:'rgba(232,69,69,.07)',fill:true,pointRadius:0,tension:.3},
    {label:'D — Mediadores/Instituciones',data:res.Ds,borderColor:colMap.D,backgroundColor:'transparent',pointRadius:0,tension:.3}
  ];
  if(mets.length>1){const r2=runNMD(N0,M0,D0,a,b,c,k,r,dias,h,'heun');dsets.push({label:'M — Heun',data:r2.Ms,borderColor:'#f5a623',backgroundColor:'transparent',pointRadius:0,tension:.3,borderDash:[4,4]});}
  const maxM=Math.max(...res.Ms),maxDay=res.ts[res.Ms.indexOf(maxM)];const finalM=res.Ms[res.Ms.length-1];
  const scenario=ov.D0===0?'Sin mediadores (14 May)':ov.c5?'Con diálogo efectivo (28 May)':ov.post?'Post-acuerdo':mets[0].toUpperCase();
  showR('rG',`<div class="rlbl">DINÁMICA SOCIAL — La Paz Metropolitana · Desde 1 May 2026 (${scenario})</div>
    <div style="display:grid;grid-template-columns:repeat(3,1fr);gap:.6rem;margin-top:.45rem;">
      <div><div class="rval" style="color:${colMap.N};">${res.Ns[res.Ns.length-1].toLocaleString()}</div><div class="rlbl">Neutrales día ${dias}</div></div>
      <div><div class="rval" style="color:${colMap.M};">${finalM.toLocaleString()}</div><div class="rlbl">Manifestantes día ${dias}</div></div>
      <div><div class="rval" style="color:${colMap.D};">${res.Ds[res.Ds.length-1].toLocaleString()}</div><div class="rlbl">Mediadores día ${dias}</div></div>
    </div>
    <div style="margin-top:.4rem;font-size:.7rem;color:var(--muted);">Pico: ${maxM.toLocaleString()} manifestantes en día ${maxDay} desde inicio</div>`);
  const step=Math.max(1,Math.floor(res.ts.length/30));
  mkChart('chG','cwG',{type:'line',data:{labels:res.ts.filter((_,i)=>i%step===0).map(t=>t.toFixed(0)),datasets:dsets.map(d=>({...d,data:d.data.filter((_,i)=>i%step===0)}))},options:{...CD,plugins:{...CD.plugins,title:{display:true,text:`Modelo NMD — La Paz/El Alto · desde 1 Mayo 2026 · ${scenario}`,color:'#5a6378',font:{family:'Space Mono',size:10}}}}});
  const st2=Math.max(1,Math.floor(res.ts.length/15));
  mkTable('tbG','twG',['Día','Fecha aprox.','N Neutrales','M Manifestantes','D Mediadores','Tendencia M'],
    res.ts.filter((_,i)=>i%st2===0).map((_,i2)=>{const idx=i2*st2;const m=res.Ms[idx];const prev=idx>0?res.Ms[Math.max(0,idx-st2)]:m;const dayLabel=dayLabels[Math.min(Math.floor(idx*h/7),dayLabels.length-1)]||'Jun-26';return[idx,dayLabel,res.Ns[idx].toLocaleString(),m.toLocaleString(),res.Ds[idx].toLocaleString(),m>prev*1.05?'↑ Sube':m<prev*0.95?'↓ Baja':'→ Estable'];}));
  const tend=finalM>M0*2?'⚠ El conflicto se amplifica masivamente (escenario sin diálogo)':finalM<M0*0.5?'✓ El conflicto tiende a resolverse (diálogo efectivo)':'→ El conflicto se estabiliza a un nivel alto';
  showI('intG',`${tend}. Simulando desde el 1 de mayo 2026 (inicio paro COB), el pico de manifestantes alcanza ${maxM.toLocaleString()} en el día ${maxDay}. ${ov.D0===0?'Sin mediadores (como el 14 mayo, cuando explotaron artefactos cerca del Palacio Quemado), el conflicto se vuelve incontrolable.':ov.c5?'Con la intervención de la Iglesia Católica y el Legislativo (28 mayo), el diálogo efectivo reduce significativamente la curva de manifestantes.':ov.post?'Post-acuerdo, el conflicto decae rápidamente. Corresponde al escenario optimista si el diálogo fructifica.':''} Los datos reales muestran que en la 4ª semana (25 may) aún se realizaban marchas masivas, confirmando que el sistema aún no había alcanzado el pico.`);
}

// ─── INIT ─────────────────────────────────────────────────────────
window.addEventListener('DOMContentLoaded',()=>{
  buildPriceInputs('tomate');
  copiarDeA();
});