/* Gray-Scott coral: periodic five-point stencil, forward Euler, dx=dt=1.
   Same equations, parameters and seeded discs as site/patterns/solver.js.
   Usage: ./simulate grid_size steps > v.raw (float32, row-major). */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
int main(int argc,char **argv){
 if(argc!=3)return 2; int n=atoi(argv[1]), steps=atoi(argv[2]); if(n<32||steps<1)return 2;
 size_t size=(size_t)n*n; float *u=malloc(size*4),*v=calloc(size,4),*a=malloc(size*4),*b=malloc(size*4);
 if(!u||!v||!a||!b)return 3; for(size_t i=0;i<size;i++)u[i]=1;
 uint32_t state=42; double cy[]={.5,.28,.72,.3,.7},cx[]={.5,.3,.68,.72,.28}; int rad=n/32; if(rad<3)rad=3;
 for(int k=0;k<5;k++){int yy=(int)(cy[k]*n),xx=(int)(cx[k]*n);
 for(int y=yy-rad;y<=yy+rad;y++)for(int x=xx-rad;x<=xx+rad;x++)if(y>=0&&y<n&&x>=0&&x<n&&(y-yy)*(y-yy)+(x-xx)*(x-xx)<=rad*rad){size_t i=(size_t)y*n+x;state=1664525u*state+1013904223u;u[i]=.5+(state/4294967296.0-.5)*.04;state=1664525u*state+1013904223u;v[i]=.25+(state/4294967296.0-.5)*.04;}}
 for(int t=0;t<steps;t++){
 #pragma omp parallel for schedule(static)
 for(int y=0;y<n;y++){int up=y?y-1:n-1,down=y==n-1?0:y+1;for(int x=0;x<n;x++){int left=x?x-1:n-1,right=x==n-1?0:x+1;size_t i=(size_t)y*n+x;float U=u[i],V=v[i],r=U*V*V;
 a[i]=U+.16f*(u[(size_t)up*n+x]+u[(size_t)down*n+x]+u[(size_t)y*n+left]+u[(size_t)y*n+right]-4*U)-r+.05f*(1-U);
 b[i]=V+.08f*(v[(size_t)up*n+x]+v[(size_t)down*n+x]+v[(size_t)y*n+left]+v[(size_t)y*n+right]-4*V)+r-(.05f+.063f)*V;}}
 float *tmp=u;u=a;a=tmp;tmp=v;v=b;b=tmp;
 if((t+1)%1000==0)fprintf(stderr,"step %d/%d\n",t+1,steps);
 }
 if(fwrite(v,sizeof(float),size,stdout)!=size)return 4;return 0;
}
