//--------------------------------------------------------------------------
//
// Description:
// 	class ClassEngine : see header file (ClassEngine.hh) for description.
//
//------------------------------------------------------------------------
//-----------------------
// This Class's Header --
//-----------------------
#include "ClassEngine.hh"
// ------------------------
// Collaborating classes --
//-------------------------
// C++
//--------------------
#include<iostream>
#include <iomanip>
#include<string>
#include<cmath>
#include <stdexcept>
#include<sstream>
#include<numeric>
#include<cassert>

//#define DBUG

using namespace std;

template<typename T> std::string str(const T &x){
  std::ostringstream os;
  os << x;
  return os.str();
};
//specilization
template<> std::string str (const float &x){
  std::ostringstream os;
  os << setprecision(8) << x;
  return os.str();
}
template<> std::string str (const double &x){
  std::ostringstream os;
  os << setprecision(16) << x;
  return os.str();
}
template<> std::string str (const bool &x){
  { return x ? "yes" : "no"; }
}

template<> std::string str (const std::string &x) {return x;}

std::string str (const char* s){return std::string(s);}

//instanciations
template std::string str(const int &x);
template std::string str(const signed char &x);
template std::string str(const unsigned char &x);
template std::string str(const short &x);
template std::string str(const unsigned short &x);
template std::string str(const unsigned int &x);
template std::string str(const long &x);
template std::string str(const unsigned long &x);
template std::string str(const long long &x);
template std::string str(const unsigned long long &x);

//---------------
// Constructors --
//----------------
ClassEngine::ClassEngine(const ClassParams& pars): cl(0),dofree(true){

  //prepare fp structure
  size_t n=pars.size();
  //
  parser_init(&fc,n,"pipo",_errmsg);

  //config
  for (size_t i=0;i<pars.size();i++){
    strcpy(fc.name[i],pars.key(i).c_str());
    strcpy(fc.value[i],pars.value(i).c_str());
    //store
    parNames.push_back(pars.key(i));
    //identify lmax
    cout << pars.key(i) << "\t" << pars.value(i) <<endl;
    if (pars.key(i)=="l_max_scalars") {
      istringstream strstrm(pars.value(i));
      strstrm >> _lmax;
    }
  }
  cout << __FILE__ << " : using lmax=" << _lmax <<endl;
  assert(_lmax>0);

    //input
  if (input_read_from_file(&fc,&pr,&ba,&th,&pt,&tr,&pm,&sp,&nl,&le,&sd,&op,&mg,_errmsg) == _FAILURE_)
    throw invalid_argument(_errmsg);

  //proetction parametres mal defini
  for (size_t i=0;i<pars.size();i++){
    if (fc.read[i] !=_TRUE_) throw invalid_argument(std::string("invalid CLASS parameter: ")+fc.name[i]);
  }

  // Compute once; the constructor already checked the native input.
  free(mg.karrayTable); mg.karrayTable=nullptr;
  computeCls();

  //cout <<"creating " << sp.ct_size << " arrays" <<endl;
  cl=new double[sp.ct_size];

  //printFC();

}


ClassEngine::ClassEngine(const ClassParams& pars,const std::string & precision_file): cl(0),dofree(true){

  struct file_content fc_precision;
  fc_precision.size = 0;
  //decode pre structure
  if (parser_read_file(const_cast<char*>(precision_file.c_str()),&fc_precision,_errmsg) == _FAILURE_){
    throw invalid_argument(_errmsg);
  }

  //pars
  struct file_content fc_input;
  fc_input.size = 0;
  fc_input.filename=new char[1];
 //prepare fc par structure
  size_t n=pars.size();
  parser_init(&fc_input,n,"pipo",_errmsg);
  //config
  for (size_t i=0;i<pars.size();i++){
    strcpy(fc_input.name[i],pars.key(i).c_str());
    strcpy(fc_input.value[i],pars.value(i).c_str());
    if (pars.key(i)=="l_max_scalars") {
      istringstream strstrm(pars.value(i));
      strstrm >> _lmax;
    }
  }
  cout << __FILE__ << " : using lmax=" << _lmax <<endl;
  assert(_lmax>0);



  //concatenate both
  if (parser_cat(&fc_input,&fc_precision,&fc,_errmsg) == _FAILURE_) throw invalid_argument(_errmsg);

  //parser_free(&fc_input);
  parser_free(&fc_precision);

  //input
  if (input_read_from_file(&fc,&pr,&ba,&th,&pt,&tr,&pm,&sp,&nl,&le,&sd,&op,&mg,_errmsg) == _FAILURE_)
    throw invalid_argument(_errmsg);

  //proetction parametres mal defini
  for (size_t i=0;i<pars.size();i++){
    if (fc.read[i] !=_TRUE_) throw invalid_argument(std::string("invalid CLASS parameter: ")+fc.name[i]);
  }

  // Compute once; the constructor already checked the native input.
  free(mg.karrayTable); mg.karrayTable=nullptr;
  computeCls();

  //cout <<"creating " << sp.ct_size << " arrays" <<endl;
  cl=new double[sp.ct_size];

  //printFC();


}



//--------------
// Destructor --
//--------------
ClassEngine::~ClassEngine()
{

  //printFC();
  dofree && freeStructs();

  delete [] cl;

}

//-----------------
// Member functions --
//-----------------
bool ClassEngine::updateParValues(const std::vector<double>& par){
  dofree && freeStructs();
  for (size_t i=0;i<par.size();i++) {
    double val=par[i];
    strcpy(fc.value[i],str(val).c_str());
    strcpy(fc.name[i],parNames[i].c_str());
#ifdef DBUG
    cout << "update par values #" << i << "\t" <<  val << "\t" << str(val).c_str() << endl;
#endif
  }
  int status=computeCls();
#ifdef DBUG
  cout << "update par status=" << status << " succes=" << _SUCCESS_ << endl;
#endif

  return (status==_SUCCESS_);
}

//print content of file_content
void ClassEngine::printFC() {
  printf("FILE_CONTENT SIZE=%d\n",fc.size);
  for (int i=0;i<fc.size;i++) printf("%d : %s = %s\n",i,fc.name[i],fc.value[i]);


}
int ClassEngine::class_main() {
  if (input_read_from_file(&fc,&pr,&ba,&th,&pt,&tr,&pm,&sp,&nl,&le,&sd,&op,&mg,_errmsg) == _FAILURE_) {
    dofree=false;
    return _FAILURE_;
  }
#define INIT(call, msg) do { if ((call) == _FAILURE_) { \
    snprintf(_errmsg,sizeof(_errmsg),"%s",(msg)); freeStructs(); \
    dofree=false; return _FAILURE_; } } while (0)
  INIT(background_init(&pr,&ba),ba.error_message);
  INIT(thermodynamics_init(&pr,&ba,&th),th.error_message);
  INIT(perturbations_init(&pr,&ba,&th,&pt),pt.error_message);
  INIT(primordial_init(&pr,&pt,&pm),pm.error_message);
  INIT(fourier_init(&pr,&ba,&th,&pt,&pm,&nl),nl.error_message);
  INIT(mgpt_init(&pr,&ba,&th,&pt,&pm,&mg,&nl,&op),mg.error_message);
  mgpt_allocated=true;
  INIT(transfer_init(&pr,&ba,&th,&pt,&nl,&tr),tr.error_message);
  INIT(harmonic_init(&pr,&ba,&pt,&pm,&nl,&tr,&sp),sp.error_message);
  INIT(lensing_init(&pr,&pt,&sp,&nl,&le),le.error_message);
  INIT(distortions_init(&pr,&ba,&th,&pt,&pm,&sd),sd.error_message);
#undef INIT
  dofree=true;
  return _SUCCESS_;
}

int ClassEngine::computeCls(){

#ifdef DBUG
  cout <<"call computecls" << endl;
  //printFC();
#endif

  int status=this->class_main();
#ifdef DBUG
  cout <<"status=" << status << endl;
#endif
  return status;

}

int
ClassEngine::freeStructs(){
  if (mgpt_allocated) {
    mgpt_free(&mg);
    mgpt_allocated=false;
  } else {
    free(mg.karrayTable);
    mg.karrayTable=nullptr;
  }
  if (sd.is_allocated) distortions_free(&sd);
  if (le.is_allocated) lensing_free(&le);
  if (sp.is_allocated) harmonic_free(&sp);
  if (tr.is_allocated) transfer_free(&tr);
  if (nl.is_allocated) fourier_free(&nl);
  if (pm.is_allocated) primordial_free(&pm);
  if (pt.is_allocated) perturbations_free(&pt);
  if (th.is_allocated) thermodynamics_free(&th);
  if (ba.is_allocated) background_free(&ba);
  return _SUCCESS_;
}

double
ClassEngine::getCl(Engine::cltype t,const long &l){

  if (!dofree) throw out_of_range("no Cl available because CLASS failed");

  if (output_total_cl_at_l(&sp,&le,&op,static_cast<double>(l),cl) == _FAILURE_){
    cerr << ">>>fail getting Cl type=" << (int)t << " @l=" << l <<endl;
    throw out_of_range(sp.error_message);
  }

  double zecl=-1;

  double tomuk=1e6*Tcmb();
  double tomuk2=tomuk*tomuk;

  switch(t)
    {
    case TT:
      (sp.has_tt==_TRUE_) ? zecl=tomuk2*cl[sp.index_ct_tt] : throw invalid_argument("no ClTT available");
      break;
    case TE:
      (sp.has_te==_TRUE_) ? zecl=tomuk2*cl[sp.index_ct_te] : throw invalid_argument("no ClTE available");
      break;
    case EE:
      (sp.has_ee==_TRUE_) ? zecl=tomuk2*cl[sp.index_ct_ee] : throw invalid_argument("no ClEE available");
      break;
    case BB:
      (sp.has_bb==_TRUE_) ? zecl=tomuk2*cl[sp.index_ct_bb] : throw invalid_argument("no ClBB available");
      break;
    case PP:
      (sp.has_pp==_TRUE_) ? zecl=cl[sp.index_ct_pp] : throw invalid_argument("no ClPhi-Phi available");
      break;
    case TP:
      (sp.has_tp==_TRUE_) ? zecl=tomuk*cl[sp.index_ct_tp] : throw invalid_argument("no ClT-Phi available");
      break;
    case EP:
      (sp.has_ep==_TRUE_) ? zecl=tomuk*cl[sp.index_ct_ep] : throw invalid_argument("no ClE-Phi available");
      break;
    }

  return zecl;

}
void
ClassEngine::getCls(const std::vector<unsigned>& lvec, //input
		      std::vector<double>& cltt,
		      std::vector<double>& clte,
		      std::vector<double>& clee,
		      std::vector<double>& clbb)
{
  cltt.resize(lvec.size());
  clte.resize(lvec.size());
  clee.resize(lvec.size());
  clbb.resize(lvec.size());

  for (size_t i=0;i<lvec.size();i++){
    try{
      cltt[i]=getCl(ClassEngine::TT,lvec[i]);
      clte[i]=getCl(ClassEngine::TE,lvec[i]);
      clee[i]=getCl(ClassEngine::EE,lvec[i]);
      clbb[i]=getCl(ClassEngine::BB,lvec[i]);
    }
    catch(exception &e){
      throw e;
    }
  }

}

bool
ClassEngine::getLensing(const std::vector<unsigned>& lvec, //input
		std::vector<double>& clpp    ,
		std::vector<double>& cltp  ,
		std::vector<double>& clep  ){


  clpp.resize(lvec.size());
  cltp.resize(lvec.size());
  clep.resize(lvec.size());

  for (size_t i=0;i<lvec.size();i++){
    try{
      clpp[i]=getCl(ClassEngine::PP,lvec[i]);
      cltp[i]=getCl(ClassEngine::TP,lvec[i]);
      clep[i]=getCl(ClassEngine::EP,lvec[i]);
    }
    catch(exception &e){
      cout << "plantage!" << endl;
      cout << __FILE__ << e.what() << endl;
      return false;
    }
  }
  return true;
}


double ClassEngine::get_f(double z)
{
  double tau;
  int index;
  double *pvecback;
  //transform redshift in conformal time
  background_tau_of_z(&ba,z,&tau);

  //pvecback must be allocated
  pvecback=(double *)malloc(ba.bg_size*sizeof(double));

  //call to fill pvecback
  background_at_tau(&ba,tau,long_info,inter_normal, &index, pvecback);



  double f_z=pvecback[ba.index_bg_f];
#ifdef DBUG
  cout << "f_of_z= "<< f_z <<endl;
#endif
  return f_z;
}


double ClassEngine::get_sigma8(double z)
{
  double tau;
  int index;
  double *pvecback;
  double sigma8 = 0.;
  //transform redshift in conformal time
  background_tau_of_z(&ba,z,&tau);

  //pvecback must be allocated
  pvecback=(double *)malloc(ba.bg_size*sizeof(double));

  //call to fill pvecback
  background_at_tau(&ba,tau,long_info,inter_normal, &index, pvecback);
  //background_at_tau(pba,tau,pba->long_info,pba->inter_normal,&last_index,pvecback);
  fourier_sigmas_at_z(&pr,&ba,&nl,8./ba.h,z,nl.index_pk_m,out_sigma,&sigma8);

#ifdef DBUG
  cout << "sigma_8= "<< sigma8 <<endl;
#endif
  return sigma8;
}

// ATTENTION FONCTION BIDON - GET omegam ! -------------------
double ClassEngine::get_Az(double z)
{
  double Dv = get_Dv(z);
  // A(z)=100DV(z)sqrt(~mh2)/cz
  double omega_bidon = 0.12 ;
  double Az = 100.*Dv*sqrt(omega_bidon)/(3.e8*z);
  return Az; // is there speed of light somewhere ?
}
//      --------------------------

double ClassEngine::get_Dv(double z)
{
  double tau;
  int index;
  double *pvecback;
  //transform redshift in conformal time
  background_tau_of_z(&ba,z,&tau);

  //pvecback must be allocated
  pvecback=(double *)malloc(ba.bg_size*sizeof(double));

  //call to fill pvecback
  background_at_tau(&ba,tau,long_info,inter_normal, &index, pvecback);


  double H_z=pvecback[ba.index_bg_H];
  double D_ang=pvecback[ba.index_bg_ang_distance];
#ifdef DBUG
  cout << "H_z= "<< H_z <<endl;
  cout << "D_ang= "<< D_ang <<endl;
#endif
  double D_v;

  D_v=pow(D_ang*(1+z),2)*z/H_z;
  D_v=pow(D_v,1./3.);
#ifdef DBUG
  cout << D_v << endl;
#endif
  return D_v;
}

double ClassEngine::get_Fz(double z)
{
  double tau;
  int index;
  double *pvecback;
  //transform redshift in conformal time
  background_tau_of_z(&ba,z,&tau);

  //pvecback must be allocated
  pvecback=(double *)malloc(ba.bg_size*sizeof(double));

  //call to fill pvecback
  background_at_tau(&ba,tau,long_info,inter_normal, &index, pvecback);


  double H_z=pvecback[ba.index_bg_H];
  double D_ang=pvecback[ba.index_bg_ang_distance];
#ifdef DBUG
  cout << "H_z= "<< H_z <<endl;
  cout << "D_ang= "<< D_ang <<endl;
#endif
  double F_z = (1.+z) * D_ang * H_z /(3.e8) ; // is there speed of light somewhere ?
  return F_z;
}

double ClassEngine::get_Hz(double z)
{
  double tau;
  int index;
  double *pvecback;
  //transform redshift in conformal time
  background_tau_of_z(&ba,z,&tau);

  //pvecback must be allocated
  pvecback=(double *)malloc(ba.bg_size*sizeof(double));

  //call to fill pvecback
  background_at_tau(&ba,tau,long_info,inter_normal, &index, pvecback);


  double H_z=pvecback[ba.index_bg_H];

  return(H_z);

}


double ClassEngine::get_Da(double z)
{
  double tau;
  int index;
  double *pvecback;
  //transform redshift in conformal time
  background_tau_of_z(&ba,z,&tau);

  //pvecback must be allocated
  pvecback=(double *)malloc(ba.bg_size*sizeof(double));

  //call to fill pvecback
  background_at_tau(&ba,tau,long_info,inter_normal, &index, pvecback);


  double H_z=pvecback[ba.index_bg_H];
  double D_ang=pvecback[ba.index_bg_ang_distance];
#ifdef DBUG
  cout << "H_z= "<< H_z <<endl;
  cout << "D_ang= "<< D_ang <<endl;
#endif
  return D_ang;
}
