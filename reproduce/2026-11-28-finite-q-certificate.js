function trim(a){ while(a.length && !a.at(-1))a.pop();return a }
function add(a,b){return trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n)))}
function scale(a,n){return trim(a.map(x=>x*n))}
function mul(a,b){if(!a.length||!b.length)return [];let r=Array(a.length+b.length-1).fill(0n);for(const [i,x] of a.entries())for(const [j,y] of b.entries())r[i+j]+=x*y;return trim(r)}
function powers(a,n){let out=[[1n]];while(out.length<=n)out.push(mul(out.at(-1),a));return out}
function primitive(a){return a}
function sign(x){return x<0n?-1:x>0n?1:0}
function sgnQ(a,l,m,n){ // AT x=(m+sqrt(m*m+4*l*n))/(2*l), root of l*x^2-m*x-n
 let u=0n,v=0n,j=1n;
 for(let i=a.length-1;i>=0;i--){[u,v]=[a[i]*j*l+v*n,u*l+v*m];j*=l}
 let b=2n*l*u+v*m, ds=m*m+4n*l*n;
 if(!b||!v||sign(b)===sign(v))return sign(b)||sign(v);
 let sq=b*b-v*v*ds;return sign(sq)*sign(b)
}
function variations(signs){const s=signs.filter(x=>x);return s.slice(1).filter((v,i)=>v!==s[i]).length}
function make(qN){const q=BigInt(qN), n=2*qN;
 let fact=[1n]; for(let j=1;j<=n;j++)fact.push(fact.at(-1)*BigInt(j));
 const [ap,bp]=[[2n*q,1n,-1n],[0n,0n,1n]].map(a=>powers(a,n));
 let C=[1n],end=[],inner=[];
 for(let k=0;k<=qN;k++){
 let j=BigInt(k), fac=4n**j*(fact[qN]/fact[qN-k])*(fact[n]/fact[2*k]);
 let term=mul(C,[2n*q-2n*j,1n]);
 end=add(end,scale(mul(C,[2n*q-6n*j,1n]),fac*2n**BigInt(n-2*k)));
 inner=add(inner,scale(mul(mul(term,ap[2*k]),bp[n-2*k]),fac));
 if(k)inner=add(inner,scale(mul(mul(C,ap[2*k-1]),bp[n-2*k+1]),-2n*j*fac));
 C=mul(C,[q-j,1n]);
 }
 return [primitive(end),primitive(inner)];
}

function mobius(a,lo,hi,D){
 const d=a.length-1; let result=[a[d]],dp=1n, bin=[1n];
 for(let i=d-1;i>=0;i--){
   dp*=D; bin=mul(bin,[1n,1n]);
   result=add(mul(result,[lo,hi]),scale(bin,a[i]*dp));
 }
 return result;
}
for(let q=2;q<=64;q++){
 const [e,i]=make(q), Q=BigInt(q), D=100000n;
 const lo=BigInt(Math.floor((1+Math.sqrt(1+12*q))/3*Number(D)))-1n;
 const hi=BigInt(Math.ceil((1+Math.sqrt(1+8*q))/2*Number(D)))+1n;
 if(!(0n<lo&&lo<hi&&3n*lo*lo-2n*lo*D-4n*Q*D*D<0n
     &&hi*hi-hi*D-2n*Q*D*D>0n))throw Error("bad enclosure");
 const changes=[variations(e.map(sign)),variations(mobius(i,lo,hi,D).map(sign))];
 const signs=[sign(e[0]),sgnQ(e,3n,2n,4n*Q),sgnQ(i,3n,2n,4n*Q),sgnQ(i,1n,1n,2n*Q)];
 if(changes.some(x=>x!==1)||String(signs)!==(q===2?"-1,0,0,1":"-1,-1,-1,1"))
  throw Error("certificate failed for q="+q);
}
console.log('Exact certificate 2--64 passed');
