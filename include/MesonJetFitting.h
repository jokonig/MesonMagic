#ifndef MESONJETFITTING
#define MESONJETFITTING

// Copied from insipiration/MesonJetFitting.h for the neutral-meson framework.
// Changes w.r.t. the original:
//  - added includes / using-declarations so that the header compiles stand-alone (ACLiC)
//  - "FitBackTimesPol3" now maps to fmode 7 (was 6, i.e. silently the Pol2 variant)
//  - GetNPar() handles fmode 7 (unchanged otherwise)

#include <TF1.h>
#include <TH1.h>
#include <TString.h>

#include <iostream>
#include <map>

using std::cout;
using std::endl;

template <class H>
struct TempFitMeson{

  TempFitMeson(TString nameFit, H* hBack, H* hTrue, H* hTrueOther, double fixed = -1){
    hBackground = hBack;
    hTrueMeson = hTrue;
    hTrueOtherMeson = hTrueOther;
    FixedScaling = fixed;
    InitMode(nameFit);
  }
  TempFitMeson(TString nameFit, H* hBack, H* hTrue){
    hBackground = hBack;
    hTrueMeson = hTrue;
    InitMode(nameFit);
  }

  void InitMode(TString nameFit){
    if(nameFit.EqualTo("FitBackTimesLinear")){
      fmode = 0;
    } else if(nameFit.EqualTo("FitBackPlusLinear")){
      fmode = 1;
    } else if(nameFit.EqualTo("FitBackTimesConst")){
      fmode = 2;
    } else if(nameFit.EqualTo("FitPol3")){
      fmode = 3;
    } else if(nameFit.EqualTo("FitPol2")){
      fmode = 4;
    } else if(nameFit.EqualTo("FitPol1")){
      fmode = 5;
    } else if(nameFit.EqualTo("FitBackTimesPol2")){
      fmode = 6;
    } else if(nameFit.EqualTo("FitBackTimesPol3")){
      fmode = 7;
    }
    cout << "fmode " << fmode << endl;
  }

  //=========================================//
  H* hBackground = nullptr;
  H* hTrueMeson = nullptr;
  H* hTrueOtherMeson = nullptr;

  double FixedScaling = -1;
  std::map<TString, int> mapFitMode;
  int fmode;

  //=========================================//
  double FitBackTimesLinear(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;
    const double w3 = pars[2];
    const double w4 = pars[3];

    double y1 = hBackground->GetBinContent(hBackground->GetXaxis()->FindFixBin(xx));
    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return y1*(w3*xx + w4) + w1*y2;
  }
  //=========================================//
  double FitBackTimesPol2(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;
    const double w3 = pars[2];
    const double w4 = pars[3];
    const double w5 = pars[4];

    double y1 = hBackground->GetBinContent(hBackground->GetXaxis()->FindFixBin(xx));
    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return y1*(w3*xx*xx + w4*xx + w5) + w1*y2;
  }

  //=========================================//
  double FitBackTimesPol3(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;
    const double w3 = pars[2];
    const double w4 = pars[3];
    const double w5 = pars[4];
    const double w6 = pars[5];

    double y1 = hBackground->GetBinContent(hBackground->GetXaxis()->FindFixBin(xx));
    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return y1*(w3*xx*xx*xx + w4*xx*xx + w5*xx + w6) + w1*y2;
  }

  //=========================================//
  double FitBackTimesConst(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;
    const double w3 = pars[2];

    double y1 = hBackground->GetBinContent(hBackground->GetXaxis()->FindFixBin(xx));
    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return y1*w3 + w1*y2;
  }

  //=========================================//
  double FitBackPlusLinear(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;
    const double w3 = pars[2];
    const double w4 = pars[3];
    const double w5 = pars[4];

    double y1 = hBackground->GetBinContent(hBackground->GetXaxis()->FindFixBin(xx));
    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return y1*w3 + w4*xx + w5 + w1*y2;
  }

  double FitPol1(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;


    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return w1*y2 + pars[2]*xx + pars[3];
  }

  double FitPol2(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;


    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return w1*y2 + pars[2]*xx*xx + pars[3]*xx + pars[4];
  }

  double FitPol3(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;


    double y2 = 0;
    if(hTrueOtherMeson){
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y2 = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return w1*y2 + pars[2]*xx*xx*xx + pars[3]*xx*xx + pars[4]*xx + pars[5];
  }

  double Fit(double* x, double* pars){
    if(fmode == 0){
      return FitBackTimesLinear(x, pars);
    } else if(fmode == 1){
      return FitBackPlusLinear(x, pars);
    } else if(fmode == 2){
      return FitBackTimesConst(x, pars);
    } else if(fmode == 3){
      return FitPol3(x, pars);
    } else if(fmode == 4){
      return FitPol2(x, pars);
    } else if(fmode == 5){
      return FitPol1(x, pars);
    } else if(fmode == 6){
      return FitBackTimesPol2(x, pars);
    } else if(fmode == 7){
      return FitBackTimesPol3(x, pars);
    }
    return 0.;
  }


  TF1* GetBackScale(TF1 *f, const char * name){
    TF1 *funcScale = nullptr;
    if(fmode == 0 || fmode == 5){
      funcScale = new TF1(name, "[0]*x + [1]", 0, 100);
      funcScale->SetParameters(f->GetParameter(2), f->GetParameter(3));
    } else if(fmode == 1){
      funcScale = new TF1(name, "[0]*x + [1] + [2]", 0, 100);
      funcScale->SetParameters(f->GetParameter(3), f->GetParameter(4), f->GetParameter(2));
    } else if (fmode == 2) {
      funcScale = new TF1(name, "[0]", 0, 100);
      funcScale->SetParameter(0, f->GetParameter(2));
    } else if (fmode == 3) {
      funcScale = new TF1(name, "[0]*x*x*x + [1]*x*x + [2]*x + [3]", 0, 100);
      funcScale->SetParameters(f->GetParameter(2), f->GetParameter(3), f->GetParameter(4), f->GetParameter(5));
    } else if (fmode == 4) {
      funcScale = new TF1(name, "[0]*x*x + [1]*x + [2]", 0, 100);
      funcScale->SetParameters(f->GetParameter(2), f->GetParameter(3), f->GetParameter(4));
    } else if(fmode == 6){
      funcScale = new TF1(name, "[0]*x*x + [1]*x + [2]", 0, 100);
      funcScale->SetParameters(f->GetParameter(2), f->GetParameter(3), f->GetParameter(4));
    } else if(fmode == 7){
      funcScale = new TF1(name, "[0]*x*x*x + [1]*x*x + [2]*x + [3]", 0, 100);
      funcScale->SetParameters(f->GetParameter(2), f->GetParameter(3), f->GetParameter(4), f->GetParameter(5));
    } else {
      cout << "No valid fmode found!" << endl;
    }
    return funcScale;
  }

  void ScaleBack(TH1 *h, TF1 *f, const char * name){
    TF1* funcScale = GetBackScale(f, name);
    if(fmode == 0 || fmode == 2 || fmode == 6 || fmode == 7){
      h->Multiply(funcScale);
    } else if(fmode == 1){
      double scaleConstBack = funcScale->GetParameter(2);
      funcScale->SetParameter(2, 0);
      for(int bin = 1; bin <= h->GetNbinsX(); ++bin){
        h->SetBinContent(bin, scaleConstBack*h->GetBinContent(bin) + funcScale->Eval(h->GetBinCenter(bin)));
        h->SetBinError(bin, scaleConstBack*h->GetBinError(bin));
      }
    } else if(fmode == 3 || fmode == 4 || fmode == 5){
      for(int i = 1; i <= h->GetXaxis()->GetNbins(); ++i){
        h->SetBinContent(i, funcScale->Eval(h->GetBinCenter(i)));
        h->SetBinError(i, 0.0*funcScale->Eval(h->GetBinCenter(i)));//??
      }
    }
  }

  TF1* GetSignalScale(TF1 *f, const char * name){
    TF1 *funcScale = nullptr;
    funcScale = new TF1(name, "[0]", 0, 100);
    funcScale->SetParameter(0, f->GetParameter(0));
    return funcScale;
  }

  void ScaleSignal(TH1 *h, TF1 *f, const char * name){
    TF1* funcScale = GetSignalScale(f, name);
    h->Multiply(funcScale);
  }

  unsigned int GetNPar(){
    unsigned int npar = 0;
    if(fmode == 0){
      npar = 4;
    } else if(fmode == 1){
      npar = 5;
    } else if(fmode == 2){
      npar = 3;
    } else if(fmode == 3){
      npar = 6;
    } else if(fmode == 4){
      npar = 5;
    } else if(fmode == 5){
      npar = 4;
    } else if(fmode == 6){
      npar = 5;
    } else if(fmode == 7){
      npar = 6;
    }
    return npar;
  }

  //=========================================//
  double FitOnlyBack(double* x, double* pars){

    const double xx = x[0]; // use x[1] to get 2nd dimension, x[2] for 3rd ...
    const double w1 = pars[0];
    const double w2 = (FixedScaling < 0) ? pars[1] : FixedScaling;

    double y = 0;
    if(hTrueOtherMeson){
      y = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx)) + (w2 * hTrueOtherMeson->GetBinContent(hTrueOtherMeson->GetXaxis()->FindFixBin(xx)));
    } else {
      y = hTrueMeson->GetBinContent(hTrueMeson->GetXaxis()->FindFixBin(xx));
    }

    return w1*y;
  }

};


inline TString GetNameBackground(TString opt, bool isMixed){
  
   if(opt.EqualTo("FitPol3")){
      return "3^{rd} order pol. BG fit";
    } else if(opt.EqualTo("FitPol2")){
      return "2^{nd} order pol. BG fit";
    } else if(opt.EqualTo("FitPol1")){
      return "linear BG fit";
    } else if (isMixed){
      return "mixed evt. BG (scaled)";
    } else {
      return "rotation BG (scaled)";
    }
}


#endif