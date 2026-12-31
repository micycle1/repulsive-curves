// Dumps reference values from the original C++ for planar curves (z = 0).
#include "tpe_flow_sc.h"
#include <cstdio>
#include <fstream>
#include <string>
using namespace LWS;
static FILE* out;
static void mat(const char* name, const Eigen::MatrixXd& M,int cols){ fprintf(out,"%s %d %d\n",name,(int)M.rows(),cols); for(int i=0;i<M.rows();i++){for(int j=0;j<cols;j++)fprintf(out,"%.17g ",M(i,j));fprintf(out,"\n");}}
int main(int argc,char**argv){
  // driver in.txt out.txt alpha beta constraints steps mode scale
  std::ifstream in(argv[1]); out=fopen(argv[2],"w");
  double a=atof(argv[3]),b=atof(argv[4]); std::string cons=argv[5]; int steps=atoi(argv[6]); std::string mode=argv[7]; double scale=atof(argv[8]);
  int nv,ne; in>>nv>>ne; std::vector<Vector3> ps(nv); std::vector<std::array<size_t,2>> es(ne);
  for(auto&p:ps){in>>p.x>>p.y;p.z=0;} for(auto&e:es)in>>e[0]>>e[1];
  PolyCurveNetwork* c=new PolyCurveNetwork(ps,es); c->pinnedAllToSurface=false;
  for(char ch:cons){ if(ch=='b')c->appliedConstraints.push_back(ConstraintType::Barycenter);
    if(ch=='e')c->appliedConstraints.push_back(ConstraintType::EdgeLengths);
    if(ch=='t')c->appliedConstraints.push_back(ConstraintType::TotalLength);
    if(ch=='p'){c->PinAllSpecialVertices(false);c->appliedConstraints.push_back(ConstraintType::Pins);} }
  mat("positions",c->positions,2);
  fprintf(out,"energy %.17g\n",TPESC::tpe_total(c,a,b));
  Eigen::MatrixXd g; g.setZero(nv,3); TPESC::FillGradientVectorDirect(c,g,a,b); mat("gradient",g,2);
  BVHNode3D* t=CreateBVHFromCurve(c); fprintf(out,"energyBH %.17g\n",SpatialTree::TPEnergyBH(c,t,a,b));
  Eigen::MatrixXd gb; gb.setZero(nv,3); SpatialTree::TPEGradientBarnesHut(c,t,gb,a,b); mat("gradientBH",gb,2); delete t;
  Eigen::MatrixXd A; A.setZero(nv,nv); SobolevCurves::SobolevGramMatrix(c,a,b,A); 
  if(nv<=80) mat("gram",A,nv);
  Eigen::MatrixXd av=A*c->positions; mat("gramTimesPositions",av,2);
  TPEFlowSolverSC s(c,a,b);
  if(scale!=1){ if(cons.find('e')!=std::string::npos)s.SetEdgeLengthScaleTarget(scale); else s.SetTotalLengthScaleTarget(scale);}
  for(int i=1;i<=steps;i++){ if(mode=="dense")s.StepSobolevLS(false,true); else if(mode=="bh")s.StepSobolevLS(true,true); else s.StepSobolevLSIterative(0,true);
    fprintf(out,"stepEnergy%d %.17g\n",i,TPESC::tpe_total(c,a,b)); 
    if(i==1||i==5||i==steps){ mat(("step"+std::to_string(i)).c_str(),c->positions,2);} }
  double z=0; for(int i=0;i<nv;i++)z=fmax(z,fabs(c->positions(i,2))); fprintf(out,"maxAbsZ %.17g\n",z); fclose(out);
}
