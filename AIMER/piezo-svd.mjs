// One-sided Jacobi SVD. Input columns become mutually orthogonal.
// Return the corresponding right singular vectors as columns.
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);
export function orthogonalize(U) {
  const V=U.map((_,i)=>U.map((_,j)=>Number(i===j)));
  for(let pass=0;pass<50;pass++) {
    let done=true;
    for(let i=0;i<U.length-1;i++) for(let j=i+1;j<U.length;j++) {
      const p=dot(U[i],U[i]),q=dot(U[j],U[j]),r=dot(U[i],U[j]);
      if(Math.abs(r)<=1e-14*Math.sqrt(p*q)) continue;
      const tau=(q-p)/(2*r);
      const t=(tau<0?-1:1)/(Math.abs(tau)+Math.hypot(1,tau));
      const c=1/Math.hypot(1,t),s=t*c;
      for(const M of [U,V]) for(let k=0;k<M[i].length;k++) {
        const x=M[i][k],y=M[j][k];
        M[i][k]=c*x-s*y;
        M[j][k]=s*x+c*y;
      }
      done=false;
    }
    if(done) break;
  }
  return V;
}
