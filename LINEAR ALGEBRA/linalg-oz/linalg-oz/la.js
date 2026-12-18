/* Shared Linear Algebra library + site shell (all math lives here) */
const LA={
pages:[
['matrix.html','Matrix Calculator','A+B','Add, subtract, multiply, scale and transpose matrices.'],
['rref.html','RREF & Linear Systems','Ax=b','Gauss-Jordan elimination with every row operation shown.'],
['detinv.html','Determinant & Inverse','|A|','Cofactor-free elimination for det(A) and A⁻¹ via [A | I].'],
['vectors.html','Vector Operations','u·v','Dot and cross product, norm, angle, projection.'],
['transform.html','Linear Transformations','T(x)','Draw how a 2×2 matrix rotates, scales, reflects or shears a shape.'],
['eigen.html','Eigenvalues & Eigenvectors','λ','Solve Av = λv and verify each result.']],
nav(on){document.getElementById('nav').innerHTML='<b>Linear Algebra of Oz</b><a href="index.html" class="'+(on==''?'on':'')+'">Home</a>'+LA.pages.map(p=>`<a href="${p[0]}" class="${p[0]==on+'.html'?'on':''}">${p[1].split(' ')[0]}</a>`).join('');
 document.body.insertAdjacentHTML('beforeend','<footer>MATH 018 · Long Examination 2 · Linear Algebra Programming Project</footer>')},
parse(s){const M=s.trim().split(/\n|;/).filter(r=>r.trim()).map(r=>r.trim().split(/[\s,]+/).map(x=>{if(x.includes('/')){const[a,b]=x.split('/');return a/b}return +x}));
 if(!M.length||M.some(r=>r.length!=M[0].length||r.some(isNaN)))throw Error('Enter a rectangular grid of numbers: spaces between columns, ";" or new line between rows.');return M},
f(x){x=+x;if(Math.abs(x)<1e-10)return'0';const r=+x.toFixed(8);if(Number.isInteger(r))return''+r;for(let d=2;d<=120;d++){const n=x*d;if(Math.abs(n-Math.round(n))<1e-9)return Math.round(n)+'/'+d}return x.toFixed(4)},
tbl(M){return'<table class="m">'+M.map(r=>'<tr>'+r.map(x=>'<td>'+LA.f(x)+'</td>').join('')+'</tr>').join('')+'</table>'},
show(h){document.getElementById('out').innerHTML=h},
fail(e){LA.show('<p class="err">'+e.message+'</p>')},
add:(A,B,s=1)=>{if(A.length!=B.length||A[0].length!=B[0].length)throw Error('A and B must have the same size.');return A.map((r,i)=>r.map((x,j)=>x+s*B[i][j]))},
mul(A,B){if(A[0].length!=B.length)throw Error('Columns of A ('+A[0].length+') must equal rows of B ('+B.length+').');return A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)))},
T:A=>A[0].map((_,j)=>A.map(r=>r[j])),
sq(A){if(A.length!=A[0].length)throw Error('This operation needs a square matrix.')},
rref(M,log){M=M.map(r=>[...r]);const n=M.length,m=M[0].length,piv=[];let r=0;
 for(let c=0;c<m&&r<n;c++){let p=r;for(let i=r;i<n;i++)if(Math.abs(M[i][c])>Math.abs(M[p][c]))p=i;if(Math.abs(M[p][c])<LA.tol)continue;
  if(p!=r){[M[p],M[r]]=[M[r],M[p]];log&&log(`R${r+1} ↔ R${p+1}`,M)}
  const d=M[r][c];if(Math.abs(d-1)>1e-12){M[r]=M[r].map(x=>x/d);log&&log(`R${r+1} → R${r+1} ÷ ${LA.f(d)}`,M)}
  for(let i=0;i<n;i++)if(i!=r&&Math.abs(M[i][c])>LA.tol){const k=M[i][c];M[i]=M[i].map((x,j)=>x-k*M[r][j]);log&&log(`R${i+1} → R${i+1} − (${LA.f(k)})·R${r+1}`,M)}
  piv.push(c);r++}
 return{R:M,piv}},
det(M){LA.sq(M);M=M.map(r=>[...r]);const n=M.length;let d=1;
 for(let c=0;c<n;c++){let p=c;for(let i=c;i<n;i++)if(Math.abs(M[i][c])>Math.abs(M[p][c]))p=i;if(Math.abs(M[p][c])<1e-12)return 0;
  if(p!=c){[M[p],M[c]]=[M[c],M[p]];d=-d}d*=M[c][c];for(let i=c+1;i<n;i++){const k=M[i][c]/M[c][c];for(let j=c;j<n;j++)M[i][j]-=k*M[c][j]}}return d},
inv(A,log){LA.sq(A);const n=A.length;const {R,piv}=LA.rref(A.map((r,i)=>[...r,...A.map((_,j)=>+(i==j))]),log);
 if(piv.slice(0,n).some((c,i)=>c!=i))return null;return R.map(r=>r.slice(n))},
nullspace(M){const {R,piv}=LA.rref(M),m=M[0].length,out=[];
 for(let f=0;f<m;f++)if(!piv.includes(f)){const v=Array(m).fill(0);v[f]=1;piv.forEach((c,i)=>v[c]=-R[i][f]);out.push(v)}return out},
qr(A){const n=A.length,R=A.map(()=>Array(n).fill(0)),q=[];
 A[0].map((_,j)=>A.map(r=>r[j])).forEach((v,j)=>{let u=[...v];q.forEach((e,i)=>{const d=e.reduce((s,x,k)=>s+x*v[k],0);R[i][j]=d;u=u.map((x,k)=>x-d*e[k])});const nr=Math.hypot(...u);R[j][j]=nr;q.push(u.map(x=>nr<1e-14?0:x/nr))});
 return{Q:A.map((_,i)=>q.map(c=>c[i])),R}},
eigvals(A){LA.sq(A);const n=A.length;
 if(n==2){const t=A[0][0]+A[1][1],d=LA.det(A),D=t*t-4*d;if(D<-1e-12)throw Error('Complex eigenvalues: '+LA.f(t/2)+' ± '+(Math.sqrt(-D)/2).toFixed(4)+'i (this tool lists real ones).');return[...new Set([(t+Math.sqrt(Math.max(D,0)))/2,(t-Math.sqrt(Math.max(D,0)))/2].map(x=>+x.toFixed(9)))]}
 let M=A;for(let i=0;i<500;i++){const {Q,R}=LA.qr(M);M=LA.mul(R,Q)}
 return[...new Set(M.map((r,i)=>+r[i].toFixed(6)))]},
vec:s=>s.trim().split(/[\s,]+/).map(x=>{if(isNaN(+x))throw Error('Vectors must contain numbers only.');return+x})
};
/* ===== eMathHelp-style calculator engine: operation, size, grid, then Your Input / Solution / Answer ===== */
LA.pages=[['matrix.html','Matrix Calculator','A+B','Add, multiply, power, transpose, rank, null space and more, with steps.'],
['rref.html','RREF & Linear Systems','rref','Gauss-Jordan elimination, rank, and solutions of Ax = b.'],
['det.html','Determinant','|A|','Find det(A) by row reduction, with every step.'],
['inv.html','Inverse','A⁻¹','Find A⁻¹ by reducing [A | I].'],
['vectors.html','Vector Calculator','u·v','Sum, dot and cross product, norm, angle, projection.'],
['transform.html','Linear Transformations','T(x)','Apply T(x) = Ax, find kernel and range, and draw the result.'],
['eigen.html','Eigenvalues & Eigenvectors','λ','Solve Av = λv with the null space of A − λI.']];
LA.tol=1e-10;
LA.opsAll=[['add','Add'],['sub','Subtract'],['mul','Multiply'],['scalar','Multiply by scalar'],['pow','Raise to power'],['T','Transpose'],['det','Find determinant'],['inv','Find inverse'],['rank','Find rank'],['rref','Find reduced row echelon form (rref)'],['trace','Find trace'],['null','Find null space and nullity'],['poly','Find characteristic polynomial'],['eig','Find eigenvalues and eigenvectors']];
LA.num=s=>{s=(''+s).trim();if(s==='')return 0;if(s.includes('/')){const[a,b]=s.split('/');return a/b}return+s};
LA.str=M=>'<table class="m">'+M.map(r=>'<tr>'+r.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</table>';
LA.detS=M=>{LA.sq(M);M=M.map(r=>[...r]);const n=M.length;let d=1,h='';const L=(t,X)=>h+=`<div class=step><small>${t}</small>${LA.tbl(X)}</div>`;
 L('Start',M);for(let c=0;c<n;c++){let p=c;for(let i=c;i<n;i++)if(Math.abs(M[i][c])>Math.abs(M[p][c]))p=i;
  if(Math.abs(M[p][c])<1e-10)return{d:0,h:h+'<p>A column has no pivot, so det(A) = 0.</p>'};
  if(p!=c){[M[p],M[c]]=[M[c],M[p]];d=-d;L(`R${c+1} ↔ R${p+1} (sign flips)`,M)}
  for(let i=c+1;i<n;i++){if(!M[i][c])continue;const k=M[i][c]/M[c][c];M[i]=M[i].map((x,j)=>x-k*M[c][j]);L(`R${i+1} → R${i+1} − (${LA.f(k)})·R${c+1}`,M)}}
 const dg=M.map((r,i)=>r[i]);return{d:dg.reduce((a,b)=>a*b,d),h:h+`<p>Triangular matrix: det(A) = ${d<0?'(−1) · ':''}${dg.map(LA.f).join(' · ')}</p>`}};
LA.sol=(R,piv,n)=>{if(piv.includes(n))return'No solution: a row reads 0 = 1, so the system is inconsistent.';
 const fr=[...Array(n).keys()].filter(c=>!piv.includes(c)),X=c=>'x<sub>'+(c+1)+'</sub>';
 if(!fr.length)return'Unique solution:<br>'+R.slice(0,n).map((r,i)=>X(i)+' = '+LA.f(r[n])).join('<br>');
 return'Infinitely many solutions (free: '+fr.map(X).join(', ')+'):<br>'+piv.map((c,i)=>X(c)+' = '+LA.f(R[i][n])+fr.map(f=>R[i][f]?(R[i][f]>0?' − ':' + ')+LA.f(Math.abs(R[i][f]))+X(f):'').join('')).join('<br>')};
LA.inputs=op=>{const A={k:'A',t:'m',def:LA.defA||'1 2 3;4 5 6;7 8 10'},B={k:'B',t:'m',def:'2 0 1;1 3 0;0 1 4'};
 if(['add','sub','mul'].includes(op))return[A,B];if(op=='scalar')return[{k:'k',t:'s',n:'Scalar',def:'2'},A];
 if(op=='pow')return[{...A,sq:1},{k:'p',t:'s',n:'Power',def:'2'}];
 if(['det','inv','trace','eig','poly'].includes(op))return[{...A,sq:1}];return[A]};
LA.run=function(op,v){const{A,B,k,p}=v,F=LA.f,T=LA.tbl,S=LA.str,out=(inp,steps,ans)=>({inp,steps,ans});let R,L='';
 const log=(t,X)=>L+=`<div class=step><small>${t}</small>${T(X)}</div>`,cell=(M,fn)=>S(M.map((r,i)=>r.map((x,j)=>fn(x,i,j)))),
 start=M=>`<div class=step><small>Start</small>${T(M)}</div>`,
 bin=(sym,R,fn)=>out(`Calculate ${T(A)} ${sym} ${T(B)}.`,`${T(A)} ${sym} ${T(B)} = ${cell(R,fn)} = ${T(R)}`,`${T(A)} ${sym} ${T(B)} = ${T(R)}`),
 col=x=>T(LA.T([x]));
 switch(op){
 case'add':R=LA.add(A,B);return bin('+',R,(x,i,j)=>`(${F(A[i][j])}) + (${F(B[i][j])})`);
 case'sub':R=LA.add(A,B,-1);return bin('−',R,(x,i,j)=>`(${F(A[i][j])}) − (${F(B[i][j])})`);
 case'mul':R=LA.mul(A,B);return bin('×',R,(x,i,j)=>A[i].map((a,t)=>`(${F(a)})(${F(B[t][j])})`).join(' + '));
 case'scalar':R=A.map(r=>r.map(x=>k*x));return out(`Calculate ${F(k)} · ${T(A)}.`,`${F(k)} · ${T(A)} = ${cell(A,x=>`(${F(k)})(${F(x)})`)} = ${T(R)}`,`${F(k)} · ${T(A)} = ${T(R)}`);
 case'pow':{LA.sq(A);if(!Number.isInteger(p)||Math.abs(p)>10)throw Error('Power must be an integer from −10 to 10.');
  const M=p<0?LA.inv(A):A;if(!M)throw Error('A is singular, so A to a negative power does not exist.');let C=A.map((r,i)=>r.map((_,j)=>+(i==j))),h='';
  for(let i=1;i<=Math.abs(p);i++){C=LA.mul(C,M);h+=`<div class=step><small>${p<0?'(A⁻¹)':'A'}<sup>${i}</sup></small>${T(C)}</div>`}
  return out(`Calculate ${T(A)}<sup>${p}</sup>.`,p?h:'Any square matrix to the power 0 is the identity matrix.',`${T(A)}<sup>${p}</sup> = ${T(C)}`)}
 case'T':return out(`Transpose ${T(A)}.`,'Rows become columns: (Aᵀ)ᵢⱼ = Aⱼᵢ.',`${T(A)}ᵀ = ${T(LA.T(A))}`);
 case'det':{const r=LA.detS(A),n=A.length;return out(`Find the determinant of ${T(A)}.`,n==2?`For a 2×2 matrix, det = ad − bc = (${F(A[0][0])})(${F(A[1][1])}) − (${F(A[0][1])})(${F(A[1][0])}).`:'Reduce to an upper triangular matrix. Row swaps flip the sign; adding a multiple of a row changes nothing.'+r.h,`det(A) = ${F(r.d)}`+(Math.abs(r.d)<1e-9?'<br>The matrix is singular (not invertible).':''))}
 case'inv':{const I=LA.inv(A,log);return out(`Find the inverse of ${T(A)}.`,`Row-reduce [A | I] until the left side becomes I; the right side is then A⁻¹.${start(A.map((r,i)=>[...r,...A.map((_,j)=>+(i==j))]))}${L}`,I?`A⁻¹ = ${T(I)}<br>Check A·A⁻¹ = ${T(LA.mul(A,I))}`:'A is singular (det = 0), so it has no inverse.')}
 case'rank':case'rref':case'sys':{const{R,piv}=LA.rref(A,log),n=A[0].length-(op=='sys'),rk=piv.filter(c=>c<n).length;
  const a=op=='rref'?`rref(A) = ${T(R)}<br>Rank = ${rk}`:op=='rank'?`rank(A) = ${rk}<br>rref = ${T(R)}`:LA.sol(R,piv,n)+`<br>Rank = ${rk}<br>rref = ${T(R)}`;
  return out(`${{rref:'Find the reduced row echelon form of',rank:'Find the rank of',sys:'Solve the linear system with augmented matrix [A | b] ='}[op]} ${T(A)}.`,start(A)+L,a)}
 case'trace':LA.sq(A);return out(`Find the trace of ${T(A)}.`,'Add the diagonal entries.',`tr(A) = ${A.map((r,i)=>F(r[i])).join(' + ')} = ${F(A.reduce((s,r,i)=>s+r[i],0))}`);
 case'null':{LA.rref(A,log);const N=LA.nullspace(A);return out(`Find the null space of ${T(A)}.`,`Row-reduce, then each free column gives one basis vector of Ax = 0.${start(A)}${L}`,N.length?`Basis: ${N.map(col).join('')}<br>Nullity = ${N.length}`:'Only the zero vector. Nullity = 0')}
 case'poly':{LA.sq(A);const n=A.length;if(n>3)throw Error('Characteristic polynomial is shown for 1×1 to 3×3 matrices.');
  const t=A.reduce((s,r,i)=>s+r[i],0),d=LA.det(A),m2=n==3?[[0,1],[0,2],[1,2]].reduce((s,[i,j])=>s+A[i][i]*A[j][j]-A[i][j]*A[j][i],0):0,
  co=n==1?[1,-t]:n==2?[1,-t,d]:[1,-t,m2,-d],s=co.map((c,i)=>{const e=n-i;if(Math.abs(c)<1e-10)return'';return(i&&c>0?' + ':c<0?(i?' − ':'−'):'')+(Math.abs(c)==1&&e?'':F(Math.abs(c)))+(e?'λ'+(e>1?'<sup>'+e+'</sup>':''):'')}).join('');
  return out(`Find the characteristic polynomial of ${T(A)}.`,`p(λ) = det(A − λI). Here tr(A) = ${F(t)}${n>1?`, det(A) = ${F(d)}`:''}${n==3?`, sum of principal 2×2 minors = ${F(m2)}`:''}.`,`p(λ) = ${s}`)}
 case'eig':{LA.sq(A);const Ls=LA.eigvals(A).sort((a,b)=>b-a);let h='',a='';LA.tol=1e-5;
  try{Ls.forEach(l=>{const B2=A.map((r,i)=>r.map((x,j)=>x-(i==j?l:0))),N=LA.nullspace(B2);if(!N.length)throw Error('Complex eigenvalues detected. This tool reports real eigenvalues only.');
   h+=`<div class=step><small>λ = ${F(l)}</small>A − λI = ${T(B2)} → null space: ${N.map(col).join('')}</div>`;a+=`λ = ${F(l)}, eigenvector${N.length>1?'s':''}: ${N.map(col).join('')}<br>`})}finally{LA.tol=1e-10}
  return out(`Find the eigenvalues and eigenvectors of ${T(A)}.`,`Eigenvalues are the roots of det(A − λI) = 0. For each λ, solve (A − λI)v = 0.${h}`,a)}
 }};
LA.runV=function(op,x){const F=LA.f,V=a=>'('+a.map(F).join(', ')+')',u=x.u[0],w=x.v?x.v[0]:[],k=x.k,dot=(a,b)=>a.reduce((s,y,i)=>s+y*b[i],0),nm=a=>Math.hypot(...a),o=(inp,steps,ans)=>({inp,steps,ans}),sub=(a,i)=>'<sub>'+i+'</sub>';
 if(['add','sub','dot','cross','angle','proj'].includes(op)&&u.length!=w.length)throw Error('u and v must have the same dimension.');
 const I=n=>`u = ${V(u)}${w.length&&!['norm','unit','scalar'].includes(op)?`, v = ${V(w)}`:''}`,Q=a=>{const s=a.reduce((t,y)=>t+y*y,0);return Number.isInteger(Math.sqrt(s))?F(Math.sqrt(s)):`√${F(s)} ≈ ${Math.sqrt(s).toFixed(4)}`};
 switch(op){
 case'add':case'sub':{const g=op=='add'?1:-1,R=u.map((y,i)=>y+g*w[i]);return o(`Calculate u ${g>0?'+':'−'} v where ${I()}.`,V(u.map((y,i)=>`${F(y)} ${g>0?'+':'−'} ${F(w[i])}`)).replace(/\(/,'(')+' = '+V(R),`u ${g>0?'+':'−'} v = ${V(R)}`)}
 case'scalar':return o(`Calculate ${F(k)}·u where ${I()}.`,`Multiply every component by ${F(k)}.`,`${F(k)}u = ${V(u.map(y=>k*y))}`);
 case'dot':return o(`Find the dot product where ${I()}.`,'u·v = u₁v₁ + u₂v₂ + … = '+u.map((y,i)=>`(${F(y)})(${F(w[i])})`).join(' + '),`u · v = ${F(dot(u,w))}`+(Math.abs(dot(u,w))<1e-9?'<br>The vectors are orthogonal.':''));
 case'cross':{if(u.length!=3)throw Error('The cross product needs 3-dimensional vectors.');const[a,b,c]=u,[d,e,f]=w,R=[b*f-c*e,c*d-a*f,a*e-b*d];
  return o(`Find the cross product where ${I()}.`,`u × v = (u₂v₃ − u₃v₂, u₃v₁ − u₁v₃, u₁v₂ − u₂v₁) = (${F(b)}·${F(f)} − ${F(c)}·${F(e)}, ${F(c)}·${F(d)} − ${F(a)}·${F(f)}, ${F(a)}·${F(e)} − ${F(b)}·${F(d)})`,`u × v = ${V(R)}`)}
 case'norm':return o(`Find the magnitude of u = ${V(u)}.`,`‖u‖ = √(${u.map(y=>`(${F(y)})²`).join(' + ')}) = √${F(u.reduce((t,y)=>t+y*y,0))}`,`‖u‖ = ${Q(u)}`);
 case'unit':{const n=nm(u);if(!n)throw Error('The zero vector has no unit vector.');return o(`Find the unit vector of u = ${V(u)}.`,`‖u‖ = ${Q(u)}, then û = u / ‖u‖.`,`û = ${V(u.map(y=>y/n))}`)}
 case'angle':{const a=nm(u),b=nm(w);if(!a||!b)throw Error('The angle needs nonzero vectors.');const c=Math.max(-1,Math.min(1,dot(u,w)/a/b)),t=Math.acos(c);
  return o(`Find the angle between ${I()}.`,`cos θ = (u·v) / (‖u‖‖v‖) = ${F(dot(u,w))} / (${a.toFixed(4)} · ${b.toFixed(4)}) = ${c.toFixed(4)}`,`θ = ${(t*180/Math.PI).toFixed(4)}° (${t.toFixed(4)} rad)`)}
 case'proj':{const d=dot(w,w);if(!d)throw Error('Cannot project onto the zero vector.');const c=dot(u,w)/d;
  return o(`Find the projection of u onto v where ${I()}.`,`proj<sub>v</sub>u = (u·v / v·v) v = (${F(dot(u,w))} / ${F(d)}) ${V(w)}`,`proj<sub>v</sub>u = ${V(w.map(y=>c*y))}`)}
 }};
LA.inputsV=op=>{const u={k:'u',t:'v',n:'Vector u',def:'1 2 3',r:1},v={k:'v',t:'v',n:'Vector v',def:'4 5 6',r:1};
 return['norm','unit'].includes(op)?[u]:op=='scalar'?[{k:'k',t:'s',n:'Scalar',def:'2'},u]:[u,v]};
LA.runT=function(op,q){const A=q.A,F=LA.f,T=LA.tbl,o=(inp,steps,ans,after)=>({inp,steps,ans,after}),col=x=>T(LA.T([x]));
 if(op=='apply'){const X=LA.T(q.x);if(A[0].length!=X.length)throw Error('Matrix columns ('+A[0].length+') must equal the vector dimension ('+X.length+').');const R=LA.mul(A,X);
  return o(`Apply T(x) = Ax with A = ${T(A)} to x = ${T(X)}.`,`Ax = ${LA.str(R.map((r,i)=>[A[i].map((a,j)=>`(${F(a)})(${F(X[j][0])})`).join(' + ')]))}`,`T(x) = ${T(R)}`)}
 if(op=='kernel'){let L='';const{piv}=LA.rref(A,(t,X)=>L+=`<div class=step><small>${t}</small>${T(X)}</div>`),N=LA.nullspace(A),m=A.length,n=A[0].length;
  return o(`Find the kernel and range of T(x) = Ax, A = ${T(A)}.`,`Row-reduce A. Free columns give the kernel; pivot columns of A give the range.${L}`,`Kernel basis: ${N.length?N.map(col).join(''):'only 0'}<br>Range basis: ${piv.length?piv.map(c=>col(A.map(r=>r[c]))).join(''):'only 0'}<br>rank + nullity = ${piv.length} + ${N.length} = ${n}<br>One-to-one: ${N.length?'no':'yes'}. Onto: ${piv.length==m?'yes':'no'}.`)}
 const d=LA.det(A);return o(`Transform the house shape by A = ${T(A)}.`,`Each point (x, y) maps to A(x, y). The columns of A are T(e₁) = (${F(A[0][0])}, ${F(A[1][0])}) and T(e₂) = (${F(A[0][1])}, ${F(A[1][1])}).`,`det(A) = ${F(d)}: areas scale by ${Math.abs(d).toFixed(3)}${d<0?' and orientation flips (a reflection)':''}${Math.abs(d)<1e-9?'; the shape collapses onto a line':''}.<br><canvas id="cv" width="520" height="520"></canvas><br>Green = original, pink = transformed.`,()=>LA.plot(A))};
LA.inputsT=op=>op=='apply'?[{k:'A',t:'m',def:'2 0;1 3'},{k:'x',t:'v',n:'Vector x',def:'1 2',r:1}]:op=='kernel'?[{k:'A',t:'m',def:'1 2 3;2 4 6'}]:[{k:'A',t:'m',def:'1 1;0 1',r:2,c:2,fix:1}];
LA.extraT=op=>op=='draw'?'<div>'+[['Rotate 45°','0.7071 -0.7071;0.7071 0.7071'],['Rotate 90°','0 -1;1 0'],['Reflect in x-axis','1 0;0 -1'],['Reflect in y = x','0 1;1 0'],['Scale ×2','2 0;0 2'],['Shear','1 1;0 1']].map(([n,m])=>`<button type="button" class="alt" data-pk="A" data-pre="${m}">${n}</button>`).join('')+'</div>':'';
LA.plot=A=>{const c=document.getElementById('cv'),g=c.getContext('2d'),S=40,P=[[0,0],[2,0],[2,1.5],[1,2.5],[0,1.5],[0,0]],pt=(M,[x,y])=>[260+(M[0][0]*x+M[0][1]*y)*S,260-(M[1][0]*x+M[1][1]*y)*S];
 g.strokeStyle='#1f6b49';for(let i=0;i<=520;i+=S){g.beginPath();g.moveTo(i,0);g.lineTo(i,520);g.moveTo(0,i);g.lineTo(520,i);g.stroke()}
 g.strokeStyle='#b9dcc8';g.beginPath();g.moveTo(260,0);g.lineTo(260,520);g.moveTo(0,260);g.lineTo(520,260);g.stroke();
 [[[[1,0],[0,1]],'#3ddc84'],[A,'#ff8cc6']].forEach(([M,col])=>{g.beginPath();P.forEach((p,i)=>g[i?'lineTo':'moveTo'](...pt(M,p)));g.strokeStyle=col;g.fillStyle=col+'55';g.lineWidth=3;g.fill();g.stroke()})};
LA.calc=function(c){const $=id=>document.getElementById(id),st={},opt=n=>[1,2,3,4,5,6].map(i=>`<option${i==n?' selected':''}>${i}</option>`).join('');
 c.inputs=c.inputs||LA.inputs;c.run=c.run||LA.run;LA.defA=c.defA;let op=c.ops[0][0],cur=[];
 const rs=(m,R,C)=>{m.v=Array.from({length:R},(_,i)=>Array.from({length:C},(_,j)=>(m.v[i]||[])[j]??'0'));m.r=R;m.c=C},
 init=s=>{if(s.t=='s'){if(st[s.k]===undefined)st[s.k]=s.def;return}
  if(!st[s.k]){const v=s.def.split(';').map(r=>r.trim().split(/\s+/));st[s.k]={v,r:v.length,c:v[0].length}}
  const m=st[s.k];if(s.r)rs(m,s.r,s.c||m.c);if(s.sq)rs(m,m.r,m.r)},
 draw=s=>{if(s.t=='s')return`<label>${s.n}:</label><input data-k="${s.k}" data-s="1" value="${st[s.k]}">`;
  const m=st[s.k],sel=(d,n)=>`<select data-k="${s.k}" data-d="${d}" aria-label="size">${opt(n)}</select>`;
  return`<label>${s.n||'Matrix '+s.k}:</label>`+(s.fix?'':'Size: '+(s.t=='v'?sel('c',m.c):s.sq?sel('r',m.r)+' × '+m.r:sel('r',m.r)+' × '+sel('c',m.c)))+`<table class="grid">${m.v.map((r,i)=>'<tr>'+r.map((x,j)=>`<td><input data-k="${s.k}" data-i="${i}" data-j="${j}" value="${x}"></td>`).join('')+'</tr>').join('')}</table>`},
 show=()=>{cur=c.inputs(op);cur.forEach(init);$('ins').innerHTML=cur.map(draw).join('')+(c.extra?c.extra(op):'')};
 $('calc').innerHTML=`<h2>${c.sub}</h2><p class="lead">${c.desc}</p><div class="box formula">${c.note}</div><div class="box form">`+(c.ops.length>1?`<label for="op">Operation:</label><select id="op">${c.ops.map(o=>`<option value="${o[0]}">${o[1]}</option>`).join('')}</select>`:'')+`<div id="ins"></div><button id="go">Calculate</button></div><div id="out"></div>`;
 show();
 $('calc').onchange=e=>{const t=e.target,d=t.dataset;if(t.id=='op'){op=t.value;LA.show('');show()}else if(d.d){const m=st[d.k],n=+t.value,sq=cur.find(s=>s.k==d.k).sq;rs(m,d.d=='r'?n:m.r,sq||d.d=='c'?n:m.c);show()}};
 $('calc').oninput=e=>{const t=e.target,d=t.dataset;if(d.s)st[d.k]=t.value;else if(d.i!==undefined)st[d.k].v[d.i][d.j]=t.value};
 $('calc').onclick=e=>{const d=e.target.dataset;if(d.pre){st[d.pk].v=d.pre.split(';').map(r=>r.trim().split(/\s+/));show();$('go').click()}};
 $('go').onclick=()=>{try{const v={};cur.forEach(s=>{if(s.t=='s'){v[s.k]=LA.num(st[s.k]);if(isNaN(v[s.k]))throw Error(s.n+' must be a number.')}else v[s.k]=st[s.k].v.map(r=>r.map(x=>{const y=LA.num(x);if(isNaN(y))throw Error('Every cell must be a number or a fraction like 1/2.');return y}))});
  const r=c.run(op,v);LA.show(`<h3>Your Input</h3><p>${r.inp}</p><h3>Solution</h3>${r.steps}<h3>Answer</h3><div class="ans">${r.ans}</div>`);r.after&&r.after()}catch(e){LA.fail(e)}}};
