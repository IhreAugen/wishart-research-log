const zero='0000000',cn=k=>new Map([[zero,k]]), v=i=>new Map([[zero.slice(0,i)+'1'+zero.slice(i+1),1]]),add=(...m)=>{const r=new Map;for(const p of m)for(const [a,b] of p)r.set(a,(r.get(a)||0)+b);return new Map([...r].filter(e=>e[1]!==0))},sc=(r,k)=>new Map([...r].map(([a,b])=>[a,b*k])),
mul=(p,q)=>{const r=new Map;for(const [a,b] of p)for(const [c,d] of q){const h=[...a].map((x,i)=>+x + +c[i]).join('');r.set(h,(r.get(h)||0)+b*d)}return new Map([...r].filter(e=>e[1]!==0))},sq=p=>mul(p,p),pr=(...p)=>p.reduce(mul,cn(1)),
der=(p,i)=>new Map([...p].filter(([a])=>+a[i]>0).map(([a,b])=>[a.slice(0,i)+(+a[i]-1)+a.slice(i+1),b*(+a[i])])), norm=p=>[...p.values()].reduce((s,x)=>s+Math.abs(x),0);
const [x,a,u,e,s,c,d]=Array.from({length:7},(_,i)=>v(i)), one=cn(1),s2=sq(s),e2=sq(e);
const p=add(mul(x,e),sc(mul(a,u),-1)),T0=add(sq(x),sq(a),sq(u),e2),T1=add(sc(mul(s,x),2),mul(d,sq(a)),mul(c,sq(u)),e2),T2=mul(s2,add(one,e2)),P0=sq(p),P1=sc(pr(s,e,p),2),P2=mul(s2,e2);
const Q=add(sc(add(one,sc(s2,2)),15),sc(add(T2,T1,mul(s2,T0)),40),sc(add(P2,P1,mul(s2,P0)),156),sc(add(sc(mul(T0,T2),2),sq(T1)),8),sc(add(mul(T0,P2),mul(T1,P1),mul(T2,P0)),40),sc(add(sc(mul(P0,P2),2),sq(P1)),15));
const g=Array.from({length:4},(_,i)=>der(Q,i));
const ev=(p,z)=>[...p].reduce((r,[a,b])=>r+b*[...a].reduce((h,k,i)=>h*z[i]**(+k),1),0);
const row=g.map(p=>Array.from({length:7},(_,j)=>norm(der(p,j))));
const gradcrit=g.map(p=>ev(p,[-1,0,0,1,.25,0,0]));
const gradcritminus=g.map(p=>ev(p,[-1,0,0,-1,.25,0,0]));
const H=row.map(r=>r.slice(0,4).reduce((a,b)=>a+b,0));
const sumg=g.map(norm).reduce((a,b)=>a+b,0);
const sumH=row.flat().reduce((a,b)=>a+b,0);
if(String(gradcrit)!=="47.25,0,0,-10.5" || String(gradcritminus)!=="47.25,0,0,10.5")throw Error("critical derivative");
console.log({gradcrit,gradcritminus,H,totH:H.reduce((a,b)=>a+b,0),sumg,sumH,row});

{
const S=10n**12n;
const I=x=>[x*S,x*S], R=(x,y)=>[x*S/y,x*S/y], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b));
const min=a=>a.reduce((p,v)=>p<v?p:v),max=a=>a.reduce((p,v)=>p>v?p:v);
const fd=n=>n/S-(n<0n&&n%S!==0n?1n:0n);
const M=(a,b)=>{let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [fd(min(z)),-fd(-max(z))]};
const sq=a=>a[0]>=0n?M(a,a):a[1]<=0n?M(neg(a),neg(a)):[0n,-fd(-max([a[0]**2n,a[1]**2n]))];
function isqrt(n){if(n<0n)throw Error("negative interval square root");let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;if(x===0n)return x;}}
const rt=a=>{let y=isqrt(a[1]*S);return [isqrt(a[0]*S),y+(y*y===a[1]*S?0n:1n)]};
const range=(p,R)=>[...p].reduce((s,[e,c])=>add(s,[...e].reduce((m,k,j)=>k==="0"?m:M(m,R[j][+k]),I(BigInt(c)))),I(0n));
const polar=(s,y)=>{let x=neg(rt(sub(I(1n),sq(y))));let c=M(R(1n,2n),add(I(1n),rt(sub(I(1n),M(I(4n),sq(s))))));return [x,neg(y),y,x,s,c,sub(I(1n),c)]};
const area=[[18n*S/100n,36n*S/100n],[0n,45n*S/100n]], ee=17n*S/10000n;
const threshold=M(R(567n,5n),[ee,ee])[1];
let count=0,closed=0,usedQ=0,usedPSD=0,maxDepth=0,minM=null,minGap=null,minLam=null;
function prove(s,y,dep){
 count++; maxDepth=Math.max(maxDepth,dep);
 const P=polar(s,y),[x,a,u,e]=P;
 const z=M(I(4n),M(s,x));
 const Q=M(R(21n,5n),add(sq(add(I(1n),z)),M(I(6n),M(sq(s),sq(y)))));
 if(Q[0]>threshold){const g=Q[0]-threshold; minGap=minGap===null?g:min([g,minGap]);closed++;usedQ++;return;}
 const re=P.map((p,i)=>(i<4?add(p,[-ee,ee]):p));
 const powers=re.map(a=>[I(1n),a,sq(a),M(sq(a),a),sq(sq(a)),M(sq(sq(a)),a)]);
 const [A,B,C,D]=g.map(p=>range(p,powers));
 const m11=neg(add(M(x,A),M(u,C))),m22=neg(add(M(a,B),M(e,D)));
 const off=neg(add(add(M(x,B),M(u,D)),add(M(a,A),M(e,C))));
 const det=sub(M(M(m11,m22),I(4n)),sq(off));
 if(m11[0]>0n&&m22[0]>0n&&det[0]>0n){const lam=(det[0]*S)/(4n*(m11[1]+m22[1])); minLam=minLam===null?lam:min([lam,minLam]);const l=min([m11[0],m22[0]]);minM=minM===null?l:min([l,minM]);closed++;usedPSD++;return;}
 if(dep>=21)throw Error("proof did not close");
 const i=s[1]-s[0]>y[1]-y[0],q=i?s:y,m=(q[0]+q[1])/2n;
 for(const v of [[q[0],m],[m,q[1]]])i?prove(v,y,dep+1):prove(s,v,dep+1);
}
// Outer cover at epsilon = 17/10000: Q(O)/(21/5) <= 459/10000.
if (!(215n**2n*10n>459n*1000n && 6n*785n**2n*200n>459n*160000n && 89n**2n<8000n && 1215n*10000n<4n*89n*35n*1000n)) throw Error("outer cover");
prove(...area,0);
if (closed!==7783||usedQ!==901||usedPSD!==6882||maxDepth!==21) throw Error("unexpected certificate replay");
if(300000n*minLam<15n*S || 300000n*minGap<2n*ee) throw Error("radial margin");
console.log({count,closed,usedQ,usedPSD,maxDepth,minScaledM:String(minM),minGap:String(minGap),minLam:String(minLam)});
}
