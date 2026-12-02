/* Gray–Scott, periodic five-point stencil, forward Euler, spacing and dt = 1. */
(function (root) {
  'use strict';
  class GrayScott {
    constructor(n = 256) {
      this.n = n; this.u = new Float32Array(n*n); this.v = new Float32Array(n*n);
      this.nextU = new Float32Array(n*n); this.nextV = new Float32Array(n*n);
      this.left = new Int32Array(n); this.right = new Int32Array(n);
      for (let i=0; i<n; i++) { this.left[i]=(i+n-1)%n; this.right[i]=(i+1)%n; }
      this.reset();
    }
    reset() {
      const n=this.n, radius=Math.max(3,Math.floor(n/32)); this.u.fill(1); this.v.fill(0);
      let state=42; const random=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296;};
      for (const [cy,cx] of [[.5,.5],[.28,.3],[.72,.68],[.3,.72],[.7,.28]]) {
        const yy=Math.floor(cy*n), xx=Math.floor(cx*n);
        for(let y=Math.max(0,yy-radius); y<=Math.min(n-1,yy+radius);y++)
          for(let x=Math.max(0,xx-radius);x<=Math.min(n-1,xx+radius);x++)
            if ((y-yy)**2+(x-xx)**2<=radius**2) {const i=y*n+x;this.u[i]=.5+(random()-.5)*.04;this.v[i]=.25+(random()-.5)*.04;}
      }
      this.steps=0;
    }
    advance(count, feed, kill) {
      const n=this.n, l=this.left, r=this.right; let u=this.u,v=this.v,nu=this.nextU,nv=this.nextV;
      for(let t=0;t<count;t++) {
        for(let y=0;y<n;y++) { const row=y*n, up=l[y]*n, down=r[y]*n;
          for(let x=0;x<n;x++) { const i=row+x, a=u[i], b=v[i], reaction=a*b*b;
            nu[i]=a+.16*(u[up+x]+u[down+x]+u[row+l[x]]+u[row+r[x]]-4*a)-reaction+feed*(1-a);
            nv[i]=b+.08*(v[up+x]+v[down+x]+v[row+l[x]]+v[row+r[x]]-4*b)+reaction-(feed+kill)*b;
          }
        }
        [u,nu]=[nu,u];[v,nv]=[nv,v];
      }
      this.u=u;this.v=v;this.nextU=nu;this.nextV=nv;this.steps+=count;
    }
  }
  if(typeof module!=='undefined'&&module.exports) module.exports=GrayScott; else root.GrayScott=GrayScott;
})(typeof globalThis==='undefined'?this:globalThis);
