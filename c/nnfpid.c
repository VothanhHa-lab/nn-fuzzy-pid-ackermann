/* nnfpid.c -- plain-C single-precision-free (double) implementation of one
 * NN-Fuzzy-PID control step, mirroring avsim.PIDCore(mode='nnfpid') + NNTuner.
 * Used (i) to count operations and memory, (ii) to time the step on the host CPU,
 * (iii) to cross-check against the Python reference (check mode).
 * Build: gcc -O2 -o nnfpid nnfpid.c -lm
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NH 10
#define NO 5
static const double LV[7] = {-1.0, -2.0/3, -1.0/3, 0.0, 1.0/3, 2.0/3, 1.0};
/* rule tables, rows: E (NB..PB), cols: EC (NB..PB); index into LV */
static const signed char RKP[7][7] = {{6,6,5,5,4,3,3},{6,6,5,4,4,3,2},{5,5,5,4,3,2,2},{5,5,4,3,2,1,1},{4,4,3,2,2,1,1},{4,3,2,1,1,1,0},{3,3,1,1,1,0,0}};
static const signed char RKI[7][7] = {{0,0,1,1,2,3,3},{0,0,1,2,2,3,3},{0,1,2,2,3,4,4},{1,1,2,3,4,5,5},{1,2,3,4,4,5,6},{3,3,4,4,5,6,6},{3,3,4,5,5,6,6}};
static const signed char RKD[7][7] = {{4,2,0,0,0,1,4},{4,2,0,1,1,2,3},{3,2,1,1,2,2,3},{3,2,2,2,2,2,3},{3,3,3,3,3,3,3},{6,2,4,4,4,4,6},{6,5,5,5,4,4,6}};

typedef struct {
  double K0[3], Ge, Gde, GI, rhoF, lo, hi, Ts, Tf, Tt, umin, umax;
  double I, eprev, de; int first;
  double W1[NH][5], b1[NH], W1_0[NH][5], W2[NO][NH], b2[NO];
  double eta, sigma, rhoN, dz, Wmax;
  double xi[5], h[NH], o[NO], K[3];
  double L, kus0, dkus, tp0, dtp, nrm, eta_ff;
} ctrl_t;

static inline double clip(double x, double a, double b){ return x<a?a:(x>b?b:x); }

static void mf7(double z, double mu[7]){ z = clip(z,-1,1); for(int l=0;l<7;l++){ double v=1.0-3.0*fabs(z-LV[l]); mu[l]= v>0?v:0; } }

static void fuzzy(double E, double EC, double f[3]){
  double me[7], mc[7], s=0, a=0, b=0, c=0;
  mf7(E,me); mf7(EC,mc);
  for(int i=0;i<7;i++){ if(me[i]==0) continue; for(int j=0;j<7;j++){ double w=me[i]*mc[j]; if(w==0) continue;
      s+=w; a+=w*LV[RKP[i][j]]; b+=w*LV[RKI[i][j]]; c+=w*LV[RKD[i][j]]; } }
  f[0]=a/s; f[1]=b/s; f[2]=c/s;
}

double step(ctrl_t *C, double e, double kap, double dkap, double v, double s0, double s1){
  double Ts=C->Ts;
  if(C->first){ C->eprev=e; C->first=0; }
  double a = Ts/(C->Tf+Ts);
  C->de = (1-a)*C->de + a*(e-C->eprev)/Ts; C->eprev=e;
  double E=e/C->Ge, EC=C->de/C->Gde, f[3]; fuzzy(E,EC,f);
  double xi[5]={clip(E,-1,1),clip(EC,-1,1),clip(C->I/C->GI,-1,1),s0,s1};
  memcpy(C->xi,xi,sizeof xi);
  for(int k=0;k<NH;k++){ double z=C->b1[k]; for(int i=0;i<5;i++) z+=C->W1[k][i]*xi[i]; C->h[k]=tanh(z); }
  for(int j=0;j<NO;j++){ double z=C->b2[j]; for(int k=0;k<NH;k++) z+=C->W2[j][k]*C->h[k]; C->o[j]=tanh(z); }
  /* adaptive steering feed-forward (kap, dkap: curvature and its slope at s+v*tp, supplied by the path module) */
  double tp = C->tp0 + C->dtp*C->o[4]; if(tp<0) tp=0;
  double kus = C->kus0 + C->dkus*C->o[3], v2=v*v;
  double ff = atan(C->L*kap) + kus*v2*kap;
  double dff0 = C->dkus*v2*kap/C->nrm, dff1 = (C->L/(1+C->L*C->L*kap*kap) + kus*v2)*dkap*v*C->dtp/C->nrm;
  for(int j=0;j<3;j++){ double sc=1.0+C->rhoF*f[j]+C->rhoN*C->o[j]; C->K[j]=C->K0[j]*clip(sc,C->lo,C->hi); }
  double u_un = C->K[0]*e + C->K[1]*C->I + C->K[2]*C->de;
  double out_un = ff-u_un, out=clip(out_un,C->umin,C->umax);
  double Ki = C->K[1]>1e-6?C->K[1]:1e-6;
  C->I += Ts*(e - (out-out_un)/(Ki*C->Tt));
  /* learning */
  double en=e/C->Ge, x[3]={e/C->Ge, C->I/C->GI, C->de/C->Gde}, g[NO];
  for(int j=0;j<3;j++) g[j] = (fabs(en)<C->dz)?0.0:-en*x[j];
  g[3] = (fabs(en)<C->dz)?0.0: en*dff0*(C->eta_ff/C->eta);
  g[4] = (fabs(en)<C->dz)?0.0: en*dff1*(C->eta_ff/C->eta);
  double nrm=1.0; for(int i=0;i<5;i++) nrm+=xi[i]*xi[i];
  double eta=C->eta/nrm, go[NO], gh[NH];
  for(int j=0;j<NO;j++) go[j]=g[j]*C->rhoN*(1-C->o[j]*C->o[j]);
  for(int k=0;k<NH;k++){ double s=0; for(int j=0;j<NO;j++) s+=C->W2[j][k]*go[j]; gh[k]=s*(1-C->h[k]*C->h[k]); }
  for(int j=0;j<NO;j++){ for(int k=0;k<NH;k++) C->W2[j][k] -= eta*go[j]*C->h[k] + C->eta*C->sigma*C->W2[j][k];
                        C->b2[j] -= eta*go[j] + C->eta*C->sigma*C->b2[j]; }
  for(int k=0;k<NH;k++){ for(int i=0;i<5;i++) C->W1[k][i] -= eta*gh[k]*xi[i] + C->eta*C->sigma*(C->W1[k][i]-C->W1_0[k][i]);
                         C->b1[k] -= eta*gh[k] + C->eta*C->sigma*C->b1[k]; }
  double n1=0,n2=0; for(int k=0;k<NH;k++){ for(int i=0;i<5;i++) n1+=C->W1[k][i]*C->W1[k][i]; for(int j=0;j<NO;j++) n2+=C->W2[j][k]*C->W2[j][k]; }
  n1=sqrt(n1); n2=sqrt(n2);
  if(n1>C->Wmax) for(int k=0;k<NH;k++) for(int i=0;i<5;i++) C->W1[k][i]*=C->Wmax/n1;
  if(n2>C->Wmax) for(int k=0;k<NH;k++) for(int j=0;j<NO;j++) C->W2[j][k]*=C->Wmax/n2;
  return out;
}

static double now_ns(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec*1e9+t.tv_nsec; }
static int cmpd(const void*a,const void*b){ double x=*(double*)a,y=*(double*)b; return (x>y)-(x<y); }

int main(int argc, char**argv){
  ctrl_t C; memset(&C,0,sizeof C);
  /* parameters from argv: K0p K0i K0d then W1 (50 values) via stdin in check mode */
  C.K0[0]=argc>1?atof(argv[1]):0.33; C.K0[1]=argc>2?atof(argv[2]):0.08; C.K0[2]=argc>3?atof(argv[3]):0.03;
  C.Ge=0.5; C.Gde=1.0; C.GI=1.0; C.rhoF=0.5; C.lo=0.8; C.hi=1.2; C.Ts=0.01; C.Tf=0.05; C.Tt=0.5;
  C.umin=-0.5236; C.umax=0.5236; C.first=1;
  C.eta=0.01; C.sigma=0.02; C.rhoN=0.5; C.dz=0.02; C.Wmax=5.0;
  C.L=2.6; C.kus0=0.004125874125874124; C.dkus=0.008; C.tp0=0.1; C.dtp=0.15; C.nrm=0.02; C.eta_ff=0.05;
  int mode = argc>4 ? atoi(argv[4]) : 0;
  if(mode==1){ /* check mode: read W1 (50) then N lines "e ff s0 s1", print out K */
    for(int k=0;k<NH;k++) for(int i=0;i<5;i++){ if(scanf("%lf",&C.W1[k][i])!=1) return 1; C.W1_0[k][i]=C.W1[k][i]; }
    double e,kap,dkap,v,s0,s1;
    while(scanf("%lf %lf %lf %lf %lf %lf",&e,&kap,&dkap,&v,&s0,&s1)==6){ double u=step(&C,e,kap,dkap,v,s0,s1); printf("%.12g %.12g %.12g %.12g\n",u,C.K[0],C.K[1],C.K[2]); }
    return 0;
  }
  srand(1); for(int k=0;k<NH;k++) for(int i=0;i<5;i++){ C.W1[k][i]=0.3*((rand()/(double)RAND_MAX)*2-1); C.W1_0[k][i]=C.W1[k][i]; }
  int N = 1000000; double *t = malloc(sizeof(double)*N); volatile double sink=0;
  for(int n=0;n<N;n++){ double e=0.3*sin(n*0.003)+0.01*((rand()/(double)RAND_MAX)-0.5);
    double t0=now_ns(); sink+=step(&C,e,0.01*sin(n*0.001),1e-4,12.0,0.5,0.1); t[n]=now_ns()-t0; }
  qsort(t,N,sizeof(double),cmpd); double s=0; for(int n=0;n<N;n++) s+=t[n];
  printf("calls %d mean_ns %.1f median_ns %.1f p99_ns %.1f p9999_ns %.1f max_ns %.1f state_bytes %zu sink %g\n",
         N, s/N, t[N/2], t[(int)(0.99*N)], t[(int)(0.9999*N)], t[N-1], sizeof(ctrl_t), sink);
  return 0;
}
