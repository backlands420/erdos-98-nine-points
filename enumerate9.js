// Enumeration part of the proof that 9 points in general position determine at least 7 distances (node, no packages).
// usage, in this folder, in this order (six and seven can be split in parts and run at the same time):
//   node enumerate9.js five
//   node enumerate9.js six PART PARTS
//   node enumerate9.js seven PART PARTS
//   node enumerate9.js nine PARTS          (needs every part of seven, same PARTS)
//   node enumerate9.js logs LOG5 LOG6      (after refute.py: every listed type must have a "refuted" line)
// A pattern is a partition of the pairs (0,1),(0,2),(1,2),(0,3),... into at most K = 6 classes, as a restricted growth string.
// refuted5.txt, refuted6.txt: types proved impossible by refute.py. survivors6.txt: every other 6-point type.
const fs=require('fs'),K=6,T0=Date.now(),[,,st,p3,p4]=process.argv;
const words=f=>fs.readFileSync(f,'utf8').split(/\s+/).filter(Boolean),dig=s=>[...s].map(Number);
const id=(i,j)=>i<j?j*(j-1)/2+i:i*(i-1)/2+j,secs=()=>((Date.now()-T0)/1000).toFixed(0)+' s';
const PM={};
function pairMaps(n){ // the action of every permutation of the vertices on the pairs
  if(PM[n])return PM[n];const r=[],go=(p,u)=>{if(p.length==n){const m=[];for(let j=0;j<n;j++)for(let i=0;i<j;i++)m.push(id(p[i],p[j]));r.push(Uint8Array.from(m));return}
    for(let i=0;i<n;i++)if(!(u>>i&1)){p.push(i);go(p,u|1<<i);p.pop()}};go([],0);return PM[n]=r}
const M=new Int8Array(16);
function canon(c,n){ // smallest relabelled string over all permutations: the name of the type
  const L=n*(n-1)/2,cur=new Uint8Array(L);let b=null;
  for(const m of pairMaps(n)){M.fill(-1);let k=0,less=b===null,ok=true;
    for(let e=0;e<L;e++){const x=c[m[e]];let y=M[x];if(y<0)y=M[x]=k++;cur[e]=y;if(!less){if(y>b[e]){ok=false;break}if(y<b[e])less=true}}
    if(ok&&less)b=Uint8Array.from(cur)}
  return b.join('')}
function local(c,n){ // necessary conditions: at most 3 points on a circle round a vertex, at most 2 on a perpendicular bisector, no rectangle
  for(let v=0;v<n;v++){const t=new Uint8Array(16);for(let u=0;u<n;u++)if(u!=v&&++t[c[id(u,v)]]>3)return false}
  for(let a=0;a<n;a++)for(let b=0;b<a;b++){let t=0;for(let x=0;x<n;x++)if(x!=a&&x!=b&&c[id(a,x)]==c[id(b,x)])t++;if(t>2)return false}
  for(let a=0;a<n;a++)for(let b=0;b<a;b++)for(let d=0;d<b;d++)for(let f=0;f<d;f++)
    if(c[id(a,b)]==c[id(d,f)]&&c[id(a,d)]==c[id(b,f)]&&c[id(a,f)]==c[id(b,d)])return false;
  return true}
const relab=t=>{const m={};let k=0;return t.map(x=>m[x]===undefined?(m[x]=k++):m[x])},memo={};
function allowed(w,S,A){ // is the pattern of w on the vertices S of a type in A?
  const q=S.length,t=[];for(let j=0;j<q;j++)for(let i=0;i<j;i++)t.push(w[id(S[i],S[j])]);
  const s=relab(t).join(''),mm=memo[q]||(memo[q]=new Map());let v=mm.get(s);if(v===undefined){v=A.has(canon(t,q));mm.set(s,v)}return v}
function extend(c,n,sets,cb){ // every pattern on n+1 points extending c whose q-subsets through the new vertex are allowed, for each [q,A] in sets
  const L=n*(n-1)/2,w=new Uint8Array(L+n);w.set(c);const subs=[];
  for(let p=0;p<n;p++){const l=[];for(const[q,A]of sets){const go=(S,s)=>{if(S.length==q-2){l.push([[...S,p,n],A]);return}for(let i=s;i<p;i++)go([...S,i],i+1)};go([],0)}subs.push(l)}
  const rec=(p,k)=>{if(p==n){if(local(w,n+1))cb(w);return}
    for(let x=0;x<Math.min(k+1,K);x++){w[L+p]=x;if(subs[p].every(([S,A])=>allowed(w,S,A)))rec(p+1,Math.max(k,x+1))}};
  rec(0,Math.max(...c)+1)}
const types=(f,n)=>new Set(words(f).map(s=>canon(dig(s),n)));
if(st=='five'){
  const no=types('refuted5.txt',5),all=new Map(),w=[];
  const go=k=>{if(w.length==10){if(local(w,5)){const s=canon(w,5);all.set(s,(all.get(s)||0)+1)}return}for(let x=0;x<Math.min(k+1,K);x++){w.push(x);go(Math.max(k,x+1));w.pop()}};go(0);
  const left=[...all.keys()].filter(s=>!no.has(s)).sort();fs.writeFileSync('five.txt',left.join('\n'));
  console.log('5-point types passing the local tests',all.size,' refuted',no.size,' left',left.length,' labelled patterns left',left.reduce((a,s)=>a+all.get(s),0))}
if(st=='six'){
  const a=+p3,b=+p4,A=new Set(words('five.txt')),no=types('refuted6.txt',6),yes=types('survivors6.txt',6),t=new Set();let n=0,miss=0,both=0;
  for(const s of [...A].filter((_,i)=>i%b==a))extend(dig(s),5,[[5,A]],w=>{n++;const c=canon(w,6);t.add(c);const x=no.has(c),y=yes.has(c);if(!x&&!y)miss++;if(x&&y)both++});
  console.log('part',a,' 6-point extensions',n,' types',t.size,' in neither list',miss,' in both lists',both,secs())}
if(st=='seven'){
  const a=+p3,b=+p4,A5=new Set(words('five.txt')),A=types('survivors6.txt',6),o=[];
  for(const s of [...A].sort().filter((_,i)=>i%b==a))extend(dig(s),6,[[5,A5],[6,A]],w=>o.push(Array.from(w).join('')));
  fs.writeFileSync(`seven_${a}.txt`,o.join('\n'));console.log('part',a,' surviving 6-point types',A.size,' 7-point extensions',o.length,secs())}
if(st=='nine'){
  const A5=new Set(words('five.txt')),A=types('survivors6.txt',6);let L=[];for(let i=0;i<+p3;i++)L.push(...words(`seven_${i}.txt`));
  let t=new Set(L.map(s=>canon(dig(s),7)));console.log('7 points: extensions',L.length,' types',t.size);
  for(const n of [7,8]){const o=[];for(const s of t)extend(dig(s),n,[[5,A5],[6,A]],w=>o.push(Array.from(w)));
    t=n==7?new Set(o.map(w=>canon(w,8))):new Set(o.map(w=>w.join('')));console.log(n+1,'points: extensions of one representative per type',o.length,' types',t.size,secs())}}
if(st=='logs'){
  const path=require('path');
  for(const[pre,f]of[[p3,'refuted5.txt'],[p4,'refuted6.txt']]){const good=new Set(),bad=new Set(),dir=path.dirname(pre),base=path.basename(pre)+'_';
    for(const g of fs.readdirSync(dir).filter(g=>g.startsWith(base)&&g.endsWith('.txt')))for(const l of fs.readFileSync(path.join(dir,g),'utf8').split(/\r?\n/)){const i=l.indexOf(' ');if(i>0)(l.slice(i+1).startsWith('refuted degree')?good:bad).add(l.slice(0,i))}
    const L=words(f),miss=L.filter(s=>!good.has(s)||bad.has(s)).length;console.log(f,'listed',L.length,miss?'INCOMPLETE, missing '+miss:'COMPLETE')}}
