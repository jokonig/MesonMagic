#include "TCanvas.h"
#include "TH1.h"
#include "TStyle.h"
#include "TPaletteAxis.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TObjString.h"
#include "TObjArray.h"
#include "TLatex.h"
#include "TLine.h"
#include "TString.h"
#include "TH2.h"
#include "TKey.h"
#include "TF1.h"
#include "TLegend.h"
#include "TColor.h"
#include "TFile.h"
#include "TSystem.h"
#include <iostream>
#include <string>
#include <boost/tokenizer.hpp>
#include <type_traits> //is_same
#include <type_traits>
#include <cstdint>

 using std::cout;
 using std::endl;
 using std::string;
 using boost::char_separator;
 using boost::tokenizer;

struct MyLegend{
  std::vector<TObject*> obj;
  std::vector<TString> str;
  std::vector<TString> str2;
  void AddEntry(TObject* obj, TString str, TString str2 = "pl"){
    this->obj.push_back(obj);
    this->str.push_back(str);
    this->str2.push_back(str2);
  }
  void Draw(double x1, double y1, double x2, double y2, double f = 43, double s = 0.035, int ncols = 1, bool drawRight = false, TString strHeader = ""){

    if(!drawRight){
      TLegend *leg = new TLegend(x1, y1, x2, y2);
      leg->SetTextFont(f);
      leg->SetTextSize(s);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetNColumns(ncols);
      for(size_t i = 0; i < obj.size(); i++){
        leg->AddEntry(obj[i], str[i].Data(), str2[i].Data());
      }
      // leg->SetHeader(strHeader);
      leg->Draw();

      TLatex l(x1+0.01, y2+s*0.75, strHeader);
      l.SetNDC();
      l.SetTextFont(f);
      l.SetTextSize(s);
      l.DrawClone("same");

    } else {
      TLegend *leg = new TLegend(x1, y1, x2, y2);
      leg->SetTextFont(f);
      leg->SetTextSize(s);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetNColumns(ncols*2);
      for(size_t i = 0; i < obj.size(); i++){
        leg->AddEntry((TObject*)nullptr, str[i].Data(), "");
        leg->AddEntry(obj[i], "", str2[i].Data());
      }
      // leg->SetHeader(strHeader);
      leg->Draw();
      TLatex l(x1+0.01, y2+s*0.75, strHeader);
      l.SetNDC();
      l.SetTextFont(f);
      l.SetTextSize(s);
      l.DrawClone("same");
    }
  }
  void Clear(){
    obj.clear();
    str.clear();
    str2.clear();
  }
};

 class MyPlot{
   public:
     MyPlot();
     ~MyPlot();

     TLegend* GetLegend(const float x = 0.6f, const float y = 0.6f, const float x2 = 0.9f, const float y2 = 0.9f, const float f = 43, const float s = 35) const;

    void GetCanvas(TCanvas *c, const float down = 0.12f, const float left = 0.12f, const float top = 0.03f, const float right = 0.03f );
    void GetCanvas(TPad *c, const float down = 0.12f, const float left = 0.12f, const float top = 0.03f, const float right = 0.03f );

    TCanvas* GetCanvas(string s = "c");

    TH1F* GetDummyHist(double min, double max, const char * name = "hDummy", int nbins = 1000);

     void DrawLatex(const double  PosX = 0.5, const double  PosY = 0.5, std::string text = "", const bool alignRight = false, const double TextSize = 0.045, const int font = 42, const double dDist = 0.05, const int color = 1, bool setNDC = true, double angle = 0.);
     void DrawLine(const double xstart = 0.5, const double ystart = 0.5, const double xend = 0.5, const double yend = 0.5, const int LineStyle = 2, const int LineWidth = 2,  const int Color = kBlack);

     template <typename C, typename T>
       void DrawHist(C *Can = nullptr, T* obj= nullptr, std::string text = "x", const std::string commands = "", const int color = 1, const int MarkStyle = 20, const float MarkSize = 1., const int Style = 62, const float Size = 0.045f, const float xoffset = 1., const float yoffset = 1., const float zoffset = 1.);
      template <typename T>
       void DrawHist(const char * namePlot, T* obj= nullptr, std::string text = "x", const std::string commands = "", const int color = 1, const int MarkStyle = 20, const float MarkSize = 1., const int Style = 62, const float Size = 0.045f, const float xoffset = 1., const float yoffset = 1., const float zoffset = 1.);
     template <typename C, typename T>
       void DrawRatioOnly(C *Can = nullptr, std::vector<T*> obj = {nullptr}, std::vector<string> legdescription = {}, std::string text = "x", const std::string commands = "", float xlow = 0.1, float xhigh = 20, float ylow = 0, float yhigh = 2);
     template <typename C, typename T>
       void DrawRatio(C *Can = nullptr, std::vector<T*> obj = {nullptr}, std::string legdescription = "x" , std::string text = "x", std::string Allcommands = "", double xlow = -1., double xhigh = -1., double ylow = -1, double yhigh = -1, double ylow2 = -1, double yhigh2 = -1, int Style = 42, const float Size = 0.035, const int color = 1, const int MarkStyle = 20, const float MarkSize = 1.5, const float xoffset = 1., const float yoffset = 1.0);
            // DrawRatio(C *Can,           std::vector<T>& obj,             std::string legdescription ,                             std::string text, std::string Allcommands,            const float xlow ,     const float xhigh, const float ylow, const float yhigh, const float ylow2, const float yhigh2, const int Style, const float Size, const int color, const int MarkStyle, const float MarkSize, const float xoffset, const float yoffset)

      void DrawLegend(double x1, double y1, double x2, double y2, double f = 42, double s = 0.04, int ncols = 1, bool drawRight = false, TString strHeader = "");

      void ClearLegend(){ myLegend->Clear(); }
     template <typename G>
      void ScaleGraph(G *g, double s = 1);

      void RemoveErrorX(TGraphAsymmErrors *gr);

     template <typename G>
      G DivideGraph(G g, G g2);

     template <typename G>
      G DivideGraphEval(G g, G g2);

      template <typename G>
      G DivideGraph(G g, TF1* f);

      template <typename H>
      H DivideHistFuncInteral(H hold, TF1* f);

    template <typename T>
      T CalcErrorGaussian(T val1, T err1, T val2, T err2, std::string op = "+");

    template <typename G>
      G AddGraph(G g, G g2);

    template <typename G>
      G CutGraph(G g, double min, double max);

    template <typename G>
      std::array<double, 2> getMinMax(G g, bool excludeZero = false);

    template <typename G>
      TH1D* RebinGraphToHist(G g, TH1* h = nullptr);

    template <typename G, typename F>
      TH1D* RebinGraphToHist(G g, std::vector<F>);

    template <typename G>
      void NormToInt(G &h, const double xlow = 0, const double xhigh = 0);
    template <typename G>
      void NormToInt(G *h, const double xlow = 0, const double xhigh = 0);
    template <typename G>
      void NormToMax(G *h);


    template <typename G>
      G* AddFuncAndHist(G *h, TF1 *f, int sign = 1 );


    TGraph* GetProfileGraphX(TH2 *h = nullptr, unsigned int reb = 1, TString method = "gaus");


    double CountInRange(TH1*h, double start, double end, double &err);


     int GetColors(const unsigned int i = 1, TString opt = "") const;
     int GetMarker(const unsigned int i = 1) const;
     int GetLineStyle(const unsigned int i = 1) const;

     void SetLegendPosForRatio(float x1, float y1, float x2, float y2){LegendPositionRatio = {x1, y1, x2, y2};}

     std::vector<size_t> getColorFromPalette(size_t size = 10, size_t pal = kRainBow);

     TString getParticleName(int code, bool isabs = true);

    double ScaleMarkerSize(int style){
      if(style == 20 || style == 24){
        return 1.;
      } else if(style == 21 || style == 25){
        return 1.;
      } else if(style == 27 || style == 33){
        return 1.4;
      } else if(style == 29 || style == 30){
        return 1.4;
      } else if(style == 34 || style == 28){
        return 1.2;
      } 
      return 1.;
    }

   private:
     TString ConvertString(TString tmp = "");

    //  std::vector<int> vcolors = {kBlue + 2, kRed + 2, kTeal - 7, kOrange + 2, kCyan - 3, kPink + 7, kGreen + 2, kYellow + 2, kAzure - 5, kMagenta + 1, kTeal + 3, kRed -1 };
     std::vector<int> vcolors = {kBlue + 1, kRed + 1, kTeal + 2, kMagenta - 3, kAzure + 7, kPink + 7, kGreen + 2, kYellow + 2, kAzure - 5, kMagenta + 1, kTeal + 3, kRed -1 };
     std::vector<int> vmarker = {20, 27, 34, 25, 24, 33, 28, 33};
     std::vector<int> vlines = {1, 2, 7};
     // std::vector<int> vlines = {1, 2, 7, 8, 9};
     std::map<int, TString> PartCodeMap;

     std::vector<float> LegendPositionRatio = {0.6f, 0.7f, 0.9f, 0.9f};

     MyLegend *myLegend = nullptr;


 };


 //________________________________________________________________________________________________________________________________________________________________________________________________
 MyPlot::MyPlot(){
   // FillPartMap();
   myLegend = new MyLegend();
 }

 //________________________________________________________________________________________________________________________________________________________________________________________________
 MyPlot::~MyPlot(){

 }




 //________________________________________________________________________________________________________________________________________________________________________________________________
 TLegend* MyPlot::GetLegend(const float x, const float y, const float x2, const float y2, const float f, const float s) const{
   TLegend *l = new TLegend(x,y,x2,y2);
   // l->SetHeader("");
   l->SetTextFont(f);
   l->SetTextSize(s);
   l->SetBorderSize(0);
   l->SetFillStyle(0);
   return l;
 }

 //________________________________________________________________________________________________________________________________________________________________________________________________
void MyPlot::DrawLine(const double xstart, const double ystart, const double xend, const double yend, const int LineStyle, const int LineWidth,  const int Color){
  TLine* l = new TLine(xstart,ystart,xend,yend);
  l->SetLineStyle(LineStyle);
  l->SetLineWidth(LineWidth);
  l->SetLineColor(Color);
  l->DrawClone("same");
}

//________________________________________________________________________________________________________________________________________________________________________________________________
void MyPlot::GetCanvas(TCanvas *c, const float down , const float left, const float top, const float right){
 c->SetTopMargin(top);
 c->SetRightMargin(right);
 c->SetLeftMargin(left);
 c->SetBottomMargin(down);
 c->SetTickx();
 c->SetTicky();
}
//________________________________________________________________________________________________________________________________________________________________________________________________
void MyPlot::GetCanvas(TPad *c, const float down , const float left, const float top, const float right){
 c->SetTopMargin(top);
 c->SetRightMargin(right);
 c->SetLeftMargin(left);
 c->SetBottomMargin(down);
 c->SetTickx();
 c->SetTicky();
}

TCanvas* MyPlot::GetCanvas(string s){
  TCanvas* c = nullptr;
  if (s.find("Wide") != std::string::npos) {
    c = new TCanvas(s.c_str(), s.c_str(), 1200, 800);
  } else {
    c = new TCanvas(s.c_str(), s.c_str(), 1200, 1000);
  }
  if (s.find("2") != std::string::npos) {
    GetCanvas(c, 0.11, 0.11, 0.02, 0.12);
  } else {
    GetCanvas(c);
  }
  return c;
}

TH1F* MyPlot::GetDummyHist(double min, double max, const char * name, int nbins){
  TH1F* h = new TH1F(name, name, nbins, min, max);
  for(int i = 0; i < nbins; ++i){
    h->SetBinContent(i+1, -1e12);
  }
  h->GetYaxis()->SetRangeUser(0., 1.05);
  return h;
}

//________________________________________________________________________________________________________________________________________________________________________________________________
int MyPlot::GetColors(const unsigned int i, TString opt) const{
  if(opt.EqualTo("")){
    if(i < vcolors.size()) return vcolors.at(i);
    else if(i - vcolors.size() < vcolors.size()) return vcolors.at(i - vcolors.size()) + 2;
    else if(i - 2*vcolors.size() < vcolors.size()) return vcolors.at(i - 2*vcolors.size()) - 4;
  } else if(opt.EqualTo("rainbow")){
    return 51 + i;
  } else if(opt.EqualTo("rainbow2")){
    return 206 + 4*i;
  }
  return i + 1;
}

//________________________________________________________________________________________________________________________________________________________________________________________________
int MyPlot::GetLineStyle(const unsigned int i) const{
 return vlines.at(i%vlines.size());
}

//________________________________________________________________________________________________________________________________________________________________________________________________
int MyPlot::GetMarker(const unsigned int i) const{
  return vmarker.at(i%vmarker.size());
}

std::vector<size_t> MyPlot::getColorFromPalette(size_t size, size_t pal){
  std::vector<size_t> vec(size);
  gStyle->SetPalette(pal);
  auto cols = TColor::GetPalette();
  int stepsize = cols.GetSize()/size;
  for(unsigned int i = 0; i < vec.size(); ++i){
    vec[i] = cols.At(stepsize*(i));
  }
  return vec;
}

TString MyPlot::getParticleName(int code, bool isabs){
  TString charge = "";
  if(isabs){
    charge = "#pm";
  } else {
    if(code > 0 ){
      charge = code > 20 ? "+" : "-";
    } else {
      charge = code < -20 ? "-" : "+";
    }
  }
  // special treatment for quarks
  if(code == 1){
    return "#it{d}";
  } else if(code == 2){
    return "#it{u}";
  }else if(code == 3){
    return "#it{s}";
  }else if(code == 4){
    return "#it{c}";
  }else if(code == 5){
    return "#it{b}";
  }else if(code == 6){
    return "#it{t}";
  }

  else if(code == -1){
    return "#bar{#it{d}}}";
  }else if(code == -2){
    return "#bar{#it{u}}";
  }else if(code == -3){
    return "#bar{#it{s}}";
  }else if(code == -4){
    return "#bar{#it{c}}";
  }else if(code == -5){
    return "#bar{#it{b}}";
  }else if(code == -6){
    return "#bar{#it{t}}";
  }

  if(std::abs(code) == 111){
    return "#pi^{0}";
  } else if(std::abs(code) == 211){
    return Form("#pi^{%s}", charge.Data());
  } else if(std::abs(code) == 113){
    return "#rho^{0}";
  } else if(std::abs(code) == 213){
    return Form("#rho^{%s}", charge.Data());
  } else if(std::abs(code) == 221){
    return "#eta";
  } else if(std::abs(code) == 331){
    return "#eta'";
  } else if(std::abs(code) == 223){
    return "#omega";
  } else if(std::abs(code) == 333){
    return "#phi";
  } else if(std::abs(code) == 130){
    return "#it{K}_{L}^{0}";
  } else if(std::abs(code) == 310){
    return "#it{K}_{S}^{0}";
  } else if(std::abs(code) == 311){
    return "#it{K}_{L}^{0}";
  } else if(std::abs(code) == 321){
    return Form("#it{K}^{%s}", charge.Data());
  } else if(std::abs(code) == 2212){
    if(isabs) return "(#it{p}+#bar{#it{p}})";
    if(code > 0) return "#it{p}";
    else return "#bar{#it{p}}";
  } else if(std::abs(code) == 2112){
    if(isabs) return "(#it{n}+#bar{#it{n}})";
    if(code > 0) return "#it{n}";
    else return "#bar{#it{n}}";
  } else if(std::abs(code) == 3122){
    if(isabs) return "(#Lambda+#bar{#Lambda})";
    if(code > 0) return "#Lambda";
    else return "#bar{#Lambda}";
  }

  return "this particle is not in the list...";

}


 //________________________________________________________________________________________________________________________________________________________________________________________________
 void MyPlot::DrawLatex(const double  PosX, const double  PosY , std::string text, const bool alignRight, const double TextSize, const int font, const double dDist, const int color, bool setNDC, double angle){

   std::vector<TString> Latex;
   char_separator<char> sep(";");
   tokenizer<char_separator<char>> tokens(text, sep);
   for (const auto& t : tokens) {
       Latex.push_back(t);
   }

   double ddistance = dDist;
   for(unsigned int i = 0; i < Latex.size(); ++i){
       TLatex l(PosX, PosY - i*dDist, Latex[i]);
       if(setNDC)l.SetNDC();
       l.SetTextFont(font);
       l.SetTextColor(color);
       l.SetTextSize(TextSize);
       if(alignRight) l.SetTextAlign(31);
       if(angle != 0.) l.SetTextAngle(angle);
       l.DrawClone("same");
   }
 }


 // void MyPlot::DrawLatex(const double  PosX, const double  PosY , TString text, const bool alignRight, const double TextSize, const int font, const double dDist, const int color){
 //
 //   std::vector<TString> Latex;
 //
 //   TObjArray *textStr = text.Tokenize(";");
 //   for(Int_t i = 0; i<textStr->GetEntries() ; i++){
 //     TObjString* tempObj     = (TObjString*) textStr->At(i);
 //     Latex.push_back( tempObj->GetString());
 //   }
 //
 //   Double_t ddistance = dDist;
 //   for(unsigned int i = 0; i < Latex.size(); ++i){
 //       TLatex l(PosX, PosY - i*dDist, Latex[i]);
 //       l.SetNDC();
 //       l.SetTextFont(font);
 //       l.SetTextColor(color);
 //       l.SetTextSize(TextSize);
 //       if(alignRight) l.SetTextAlign(31);
 //       l.DrawClone("same");
 //   }
 // }

 //________________________________________________________________________________________________________________________________________________________________________________________________
template <typename T>
void MyPlot::DrawHist(const char * namePlot, T* obj, std::string text, std::string commands, const int color, const int MarkStyle, const float MarkSize, const int Style, const float Size , const float xoffset, const float yoffset, const float zoffset){
  auto Can = GetCanvas("Can");
  DrawHist(Can, obj, text, commands, color, MarkStyle, MarkSize, Style, Size, xoffset, yoffset, zoffset);
  Can->SaveAs(namePlot);
}

 //________________________________________________________________________________________________________________________________________________________________________________________________
template <typename C, typename T>
void MyPlot::DrawHist(C *Can, T* obj, std::string text, std::string commands, const int color, const int MarkStyle, const float MarkSize, const int Style, const float Size , const float xoffset, const float yoffset, const float zoffset){

  // Axis label stuff
  std::vector<TString> AxisLabel;
  char_separator<char> sep(";");
    tokenizer<char_separator<char>> tokens(text, sep);
    for (const auto& t : tokens) {
         TString tmp = ConvertString((TString) t);
        AxisLabel.push_back(tmp);
    }



  if(commands.find("same") == std::string::npos){
    if(commands.find("logx") != std::string::npos) Can->SetLogx();
    else Can->SetLogx(0);
    if(commands.find("logy") != std::string::npos) Can->SetLogy();
    else Can->SetLogy(0);
    if(commands.find("logz") != std::string::npos) Can->SetLogz();
    else Can->SetLogz(0);

    // clear legend
    myLegend->Clear();
  }
  Can->cd();

  // check for legend labels
  TString legStyle = (commands.find("E2") != std::string::npos || commands.find("Alpha") != std::string::npos) ? "fpe" : "pel";
  if(commands.find("Draw:same,l") != std::string::npos || (commands.find("hist,") != std::string::npos && commands.find("p") == std::string::npos) || commands.find("Draw:l") != std::string::npos || commands.find("hist,c") != std::string::npos || commands.find("hist,l") != std::string::npos) legStyle = "l";
  if(commands.find(",L,") != std::string::npos && (commands.find("E3") != std::string::npos || commands.find("E2") != std::string::npos)) legStyle = "lf";
  if constexpr (std::is_base_of<TF1, T>::value) legStyle = "l";
  cout << "legStyle " << legStyle << endl;
  std::vector<TString> LegendLabel;
  char_separator<char> sepLeg(";");
  tokenizer<char_separator<char>> tokensLeg(commands, sepLeg);
  for (auto& t : tokensLeg) {
        if(t.find("leg:") != std::string::npos){
          TString tmp = ConvertString((TString) t);
          tmp.ReplaceAll("leg:","");
          myLegend->AddEntry(obj, tmp.Data(), legStyle);
        }
  }


  // set standard plotting stuff
  obj->SetLineColor(color);
  if(commands.find("fillAlpha") != std::string::npos || commands.find("FillAlpha") != std::string::npos){
    obj->SetFillColorAlpha(color, 0.35);
    obj->SetFillStyle(1001);
  }
  else if(commands.find("fill") != std::string::npos){
    obj->SetFillColor(color);
    obj->SetFillStyle(1001);
  } else {
    obj->SetFillStyle(0);
  }
  obj->SetMarkerColor(color);
  obj->SetMarkerStyle(MarkStyle);
  if(MarkStyle < 10){
    obj->SetLineStyle(MarkStyle);
  } else {
    obj->SetLineStyle(1);
  }
  if(MarkStyle < 10){
    obj->SetMarkerSize(0.001);
  } else {
    obj->SetMarkerSize(MarkSize);
  }
  obj->SetLineWidth(MarkSize);
  if(commands.find("LineWidth1") != std::string::npos) obj->SetLineWidth(1);
  if(commands.find("LineWidth2") != std::string::npos) obj->SetLineWidth(2);
  if(commands.find("LineWidth3") != std::string::npos) obj->SetLineWidth(3);
  if(commands.find("LineWidth4") != std::string::npos) obj->SetLineWidth(4);
  if constexpr (std::is_base_of<TH1, T>::value || std::is_base_of<TH2, T>::value) obj->SetStats(0);
  obj->SetTitle("");
  

  //Setting axis titles
  std::vector<TAxis*> axis;
  axis.push_back(obj->GetXaxis());
  axis.push_back(obj->GetYaxis());
  // if constexpr (boost::is_same<T, TH2*>::value) { // works in principle
  if constexpr (std::is_base_of<TH2, T>::value) {
    axis.push_back(obj->GetZaxis());
  }
  obj->GetXaxis()->SetTitleOffset(xoffset);
  obj->GetYaxis()->SetTitleOffset(yoffset);
  if constexpr (std::is_base_of<TH2, T>::value) {
    obj->GetZaxis()->SetTitleOffset(zoffset);
  }

  // if constexpr (std::is_base_of<TH1, T>::value && !std::is_base_of<TH2, T>::value) {
  //   if(commands.find("range") != std::string::npos){
  //     obj->GetYaxis()->SetRangeUser()
  //   }
  // }

  // Set axis labels
  for(unsigned int i = 0; i < AxisLabel.size(); ++i){
    axis.at(i)->SetTitleFont(Style);
    axis.at(i)->SetTitleSize(Size);
    axis.at(i)->SetLabelFont(Style > 60 == true ? Style-20 : Style);
    axis.at(i)->SetLabelSize(0.8*Size);
    axis.at(i)->SetTitle(AxisLabel.at(i));
    cout << "Setting axis label for axis " << i << endl;
  }
  if constexpr (std::is_base_of<TH2, T>::value) {
    cout << "Setting label size again" << endl;
    obj->GetZaxis()->SetTitleFont(Style);
    obj->GetZaxis()->SetTitleSize(Size);
    obj->GetZaxis()->SetLabelFont(Style > 60 == true ? Style-20 : Style);
    obj->GetZaxis()->SetLabelSize(0.8*Size);
  }
  // Draw the histo onto canvas if wanted
  if(commands.find("DrawCopy:") != std::string::npos) {
    if constexpr (std::is_same<TGraphAsymmErrors, T>::value){
      cout << "Not available for TGraphAsym...\n";
    } else {
      size_t pos = commands.find("DrawCopy:"); //find location of word
      commands.erase(0,pos+9);
      if constexpr (std::is_base_of<TH1, T>::value || std::is_base_of<TH2, T>::value){
        obj->DrawCopy(commands.c_str());
      } else {
        obj->Draw(commands.c_str());
      }
    }
  }else if(commands.find("DrawClone:") != std::string::npos) {
    size_t pos = commands.find("DrawClone:"); //find location of word
    commands.erase(0,pos+10);
    obj->DrawClone(commands.c_str());
  }else if(commands.find("Draw:") != std::string::npos) {
    size_t pos = commands.find("Draw:"); //find location of word
    commands.erase(0,pos+5);
    obj->Draw(commands.c_str());
  }

  if constexpr (std::is_base_of<TH2, T>::value) {
    TPaletteAxis *palette = (TPaletteAxis*)obj->GetListOfFunctions()->FindObject("palette");
    if (palette) {
        int labelFont = (Style > 60) ? Style - 20 : Style;
        palette->SetLabelFont(labelFont);
        palette->SetLabelSize(0.8 * Size);
        palette->SetTitleFont(Style);
        palette->SetTitleSize(Size);
    }
  }
}


template <typename C, typename T>
void MyPlot::DrawRatioOnly(C *Can , std::vector<T*> obj, std::vector<string> legdescription, std::string text, const std::string commands, float xlow, float xhigh, float ylow, float yhigh){

  T* ref = (T*) obj.at(0)->Clone("href");
  for(unsigned int i = 0; i < obj.size(); i++){
    cout<<i<<endl;
    if(commands.find("Binominal") != std::string::npos) obj.at(i)->Divide(obj.at(i), ref, 1, 1, "B");
    else obj.at(i)->Divide(ref);
  }
  int ncolls = 1;
  if(obj.size() > 3) ncolls = 2;
  TLegend *leg = GetLegend(0.15, 0.92-(obj.size()/ncolls)*0.05, 0.15 + ncolls*0.3, 0.92);
  leg->SetNColumns(ncolls);
  TH1F hdummy("hdummy", "hdummy", 1, xlow, xhigh);
  hdummy.GetYaxis()->SetRangeUser(ylow, yhigh);
  DrawHist(Can, &hdummy, Form("%s", text.c_str()), Form("%s,", commands.c_str()));
  hdummy.DrawCopy();
  for(unsigned int i = 1; i < obj.size(); ++i){
    obj.at(i)->GetXaxis()->SetRangeUser(xlow, xhigh);
    obj.at(i)->GetYaxis()->SetRangeUser(ylow, yhigh);
    cout<<i<<endl;
    DrawHist(Can, obj.at(i), Form("%s", text.c_str()), Form("%s,Draw:same", commands.c_str()), GetColors(i), GetMarker(i), 1.4);
    leg->AddEntry(obj.at(i), Form("%s", legdescription.at(i).c_str()), "p");
  }
  DrawLine(xlow, 1, xhigh, 1, 2, 2, kGray + 2);
  leg->Draw();

}

//________________________________________________________________________________________________________________________________________________________________________________________________
void MyPlot::DrawLegend(double x1, double y1, double x2, double y2, double f, double s, int ncols, bool drawRight, TString strHeader){
  myLegend->Draw(x1, y1, x2, y2, f, s, ncols, drawRight, strHeader);
}


//________________________________________________________________________________________________________________________________________________________________________________________________
template <typename C, typename T>
void MyPlot::DrawRatio(C *Can, std::vector<T*> obj, std::string legdescription , std::string text, std::string Allcommands, double xlow , double xhigh, double ylow, double yhigh, double ylow2, double yhigh2, const int Style, const float Size, const int color, const int MarkStyle, const float MarkSize, const float xoffset, const float yoffset){

 if(obj.size() < 2) {
   std::cout<<"Less than two Objects for ratio plotting... "<<std::endl;
   return;
 }

 std::vector<TString> LegendLabel;
 char_separator<char> sep(";");
 tokenizer<char_separator<char>> tokens(legdescription, sep);
 for (const auto& t : tokens) {

      TString tmp = ConvertString(t);
     LegendLabel.push_back(tmp);
 }

 if(obj.size() != LegendLabel.size()){
   std::cout<<"legend description does not match input"<<std::endl;
   return;
 }

 std::vector<TString> AxisLabel;
 tokenizer<char_separator<char>> tokens2(text, sep);
 for (const auto& t : tokens2) {
   TString tmp = ConvertString(t);
     AxisLabel.push_back(tmp);
 }
 if(AxisLabel.size() < 3){cout<<"not enugh axis labels provided...";return;}

 // To draw a TLatex in pad 1:
 // commands... ?lat1;lat2lat3...
 TString commands;
 TString Latexcommands;
 char_separator<char> sepLatex("?");
 tokenizer<char_separator<char>> Commandstokens(Allcommands, sepLatex);
 int counter = 0;
 for (const auto& t : Commandstokens) {
      TString tmp = ConvertString(t);
      if (counter == 0) commands = tmp;
      else Latexcommands = tmp;
      counter++;
 }

 cout << "commands " << commands << endl;

 std::vector<T*> objRatio;
 objRatio.resize(obj.size() - 1);
 for(unsigned int i = 1; i < obj.size(); ++i){
   objRatio[i-1] = (T*) obj[i]->Clone(Form("ratio_%i",i));
   if(commands.Contains("divB"))objRatio[i-1]->Divide(objRatio[i-1], obj[0],1, 1, "b");
   else objRatio[i-1]->Divide(obj[0]);
 }

 TPad *padHigh = new TPad("p1","p1",0.,0.4,1.,1.);
 GetCanvas(padHigh, 0.001, 0.18, 0.03, 0.01);

 TPad *padLow = new TPad("p2","p2",0.,0.,1.,0.4);
 GetCanvas(padLow, 0.2, 0.18, 0.001, 0.01);
 Can->cd();

 
 padHigh->Draw();
 padLow->Draw();


 int icol = 1;
 icol = ((int)obj.size() / 5) + 1;
//  TLegend* leg = GetLegend(LegendPositionRatio.at(0) - 0.1*(icol-1) ,0.95 - 0.05*(obj.size() + 1)/icol,LegendPositionRatio.at(2),LegendPositionRatio.at(3));
 TLegend* leg = GetLegend(LegendPositionRatio.at(0), LegendPositionRatio.at(1), LegendPositionRatio.at(0) + 0.2*icol ,LegendPositionRatio.at(1) - 0.05*(obj.size() + 1)/icol);
 leg->SetNColumns(icol);


 // recalculate ranges for histograms
 if(xlow == -1 && xhigh == -1){
   xlow = obj.at(0)->GetBinLowEdge(1) - obj.at(0)->GetBinWidth(1);
   xhigh = obj.at(0)->GetBinCenter(obj.at(0)->GetNbinsX()) + 2*obj.at(0)->GetBinWidth(obj.at(0)->GetNbinsX());
   obj.at(0)->GetMinimumAndMaximum(ylow, yhigh);
   for(const auto& i : obj){
     double tmpLow = i->GetMinimum();
     if( tmpLow < ylow) ylow = tmpLow;
     double tmpHigh = i->GetMaximum();
     if( tmpHigh > yhigh) yhigh = tmpHigh;
   }

  if(commands.Contains("logy")) yhigh*=3;
  else yhigh*=1.3;

 }

 if(commands.Contains("logy") && ylow <= 0){
   std::cerr<<"WARNING: Trying to set logY even if some bin contents are 0, setting yhigh to e-6\n";
   ylow=1e-6;
 }


 padHigh->cd();
 TH2F* dummyhist = new TH2F("hdummy","hdummy",1,xlow, xhigh, 1, ylow, yhigh);

 // Draw dummy histo
 DrawHist(padHigh, dummyhist, Form("x;%s",AxisLabel[2].Data()), Form("%s%sDraw:", commands.Contains("logy") == true ? "logy;" : "", commands.Contains("logx") == true ? "logx;" : ""), kBlack, MarkStyle, MarkSize, 62, Size/0.6, xoffset, yoffset+0.4);
 // draw all other histos
 for(unsigned int i = 0; i < obj.size(); ++i){
   DrawHist(padHigh,obj[i], "","Draw:same",GetColors(i),MarkStyle, MarkSize);
   leg->AddEntry(obj[i], LegendLabel[i], "p");
 }
 leg->Draw("same");


 // cout<<"Latex Command: "<<Latexcommands<<endl;
 if(commands.Contains("left")) DrawLatex(0.2, 0.95 - 0.05*obj.size() - 0.15, Latexcommands.Data());
 else DrawLatex(0.55,0.95 - 0.05*obj.size() - 0.15, Latexcommands.Data());

 padLow->cd();

 // recalculate ranges for histograms
 if(ylow2 == yhigh2 && ylow2 == -1){
   objRatio.at(0)->GetMinimumAndMaximum(ylow2, yhigh2);
   for(const auto& i : objRatio){
     float tmpLow = i->GetMinimum();
     if( tmpLow < ylow2) ylow2 = tmpLow;
     float tmpHigh = i->GetMaximum();
     if( tmpHigh > yhigh2) yhigh2 = tmpHigh;
   }
 }

 TH2F* dummyhist2 = new TH2F("hdummy2","hdummy2",1,xlow, xhigh, 1, ylow2, yhigh2);
  DrawHist(padLow, dummyhist2, Form("%s;%s",AxisLabel[0].Data(),AxisLabel[1].Data()), Form("%sDraw:", commands.Contains("logx") == true ? "logx;" : ""), kBlack, MarkStyle, MarkSize, 62, Size/0.4, xoffset, yoffset);

 for(unsigned int i = 0; i < objRatio.size(); ++i){
   // NicePlotting(*objRatio[i], "","" , 43,45,GetColors(i+1),MarkStyle, MarkSize);
   DrawHist(padLow,objRatio[i], "","Draw:same",GetColors(i+1),MarkStyle, MarkSize);
   // objRatio[i]->Draw("samep");
 }
 DrawLine(xlow, 1, xhigh, 1);

 padHigh->cd();
}


template <typename G>
void MyPlot::ScaleGraph(G *g, double s){
  for(int i = 0; i < g->GetN(); ++i){
    double x, y;
    g->GetPoint(i, x, y);
    g->SetPointY(i, y*s);
    if constexpr (std::is_same<TGraphAsymmErrors, G>::value){
      // double xe, ye;
      double yeHigh = g->GetErrorYhigh(i);
      double yeLow = g->GetErrorYlow(i);
      g->SetPointEYhigh(i, yeHigh*s);
      g->SetPointEYlow(i, yeLow*s);
    }
    else if constexpr (std::is_same<TGraphErrors, G>::value){
      double xe = g->GetErrorX(i);
      double ye = g->GetErrorY(i);
      g->SetPointError(i, xe, ye*s);
    }
  }
}

template <typename G>
G MyPlot::DivideGraph(G g, G g2){
  G gr = (G) g->Clone();
  if(g->GetN() != g2->GetN()){
    printf("The two graphs dont have the same number of points...\nUsing Eval function\n");
    return DivideGraphEval(g, g2);
  }
  for(int i = 0; i < g->GetN(); ++i){
    double y1 = g->GetPointY(i);
    double y2 = g2->GetPointY(i);
    gr->SetPointY(i, y2 == 0 ? 1 : y1/y2);

    if constexpr (std::is_same<TGraphAsymmErrors, G>::value){
      double yeHigh = g->GetErrorYhigh(i);
      double yeHigh2 = g2->GetErrorYhigh(i);
      gr->SetPointEYhigh(i, CalcErrorGaussian(y1, yeHigh, y2, yeHigh2, "/") ); // wrong!
      gr->SetPointEYlow(i, CalcErrorGaussian(y1, yeHigh, y2, yeHigh2, "/")); // wrong!
    }
    else if constexpr (std::is_same<TGraphErrors, G>::value){
      double xe = g->GetErrorX(i);
      double ye = g->GetErrorY(i);
      gr->SetPointError(i, xe, y2 == 0 ? 1 : ye/y2); // wrong!
    }

  }
  return gr;
}

template <typename G>
G MyPlot::DivideGraph(G g, TF1* f){
  // G gr = (G) g->Clone();
  std::vector<double> vx(g->GetN());
  std::vector<double> vy(g->GetN());
  std::vector<double> vex(g->GetN());
  std::vector<double> vey(g->GetN());
  for(int i = 0; i < g->GetN(); ++i){
    double y = g->GetPointY(i);
    double x = g->GetPointX(i);

    TH1F h("htmp", "htmp", 1,x-0.5, x+0.5);
    h.SetBinContent(1, y);

    vx[i] = x;
    vy[i] = y/f->Eval(x);

    if constexpr (std::is_same<TGraphAsymmErrors, G>::value || std::is_same<TGraphAsymmErrors*, G>::value){
      h.SetBinError(1, g->GetErrorYhigh(i));
      h.Divide(f);
      vey[i] = h.GetBinError(1);
      vex[i] = g->GetErrorXhigh(i);
    } else if constexpr (std::is_same<TGraphErrors, G>::value || std::is_same<TGraphErrors*, G>::value){
      h.SetBinError(1, g->GetErrorY(i));
      h.Divide(f);
      vey[i] = h.GetBinError(1);
      vex[i] = g->GetErrorX(i);
    }
  }
  G gr;
  if constexpr (std::is_same<TGraphAsymmErrors, G>::value || std::is_same<TGraphAsymmErrors*, G>::value){
    gr = new TGraphAsymmErrors(vx.size(), vx.data(), vy.data(), vex.data(), vex.data(), vey.data(), vey.data());
  } else if constexpr (std::is_same<TGraphErrors, G>::value || std::is_same<TGraphErrors*, G>::value){
    gr = new TGraphErrors(vx.size(), vx.data(), vy.data(), vex.data(), vey.data());
  }
  gr->SetMarkerStyle(g->GetMarkerStyle());
  gr->SetMarkerSize(g->GetMarkerSize());
  gr->SetMarkerColor(g->GetMarkerColor());
  gr->SetLineColor(g->GetLineColor());
  return gr;
}

template <typename H>
H MyPlot::DivideHistFuncInteral(H hold, TF1* f){
  H h = (H) hold->Clone(Form("%s_div", hold->GetName()));
  for(int i = 1; i <= h->GetNbinsX(); ++i){
    double xlow = h->GetBinLowEdge(i);
    double xhigh = h->GetBinLowEdge(i) + h->GetBinWidth(i);
    double integral = f->Integral(xlow, xhigh)/(xhigh - xlow);
    if(integral != 0){
      double content = h->GetBinContent(i);
      double error = h->GetBinError(i);
      h->SetBinContent(i, content/integral);
      h->SetBinError(i, error/integral);
    } else {
      h->SetBinContent(i, 0);
      h->SetBinError(i, 0);
    }
  }
  return h;

}

template <typename T>
T MyPlot::CalcErrorGaussian(T val1, T err1, T val2, T err2, std::string op){
  T err = 0;
  if(op.find("+") != std::string::npos){
    err = sqrt(err1*err1 + err2 + err2);
  }
  else if(op.find("-") != std::string::npos){
    err = sqrt(err1*err1 + err2 + err2);
  }
  else if(op.find("*") != std::string::npos){
    err = sqrt(val1*val1*err1*err1 + val2*val2*err2*err2);
  }
  else if(op.find("/") != std::string::npos){
    if(val2 == 0) return 1e12;
    cout << "found division!\n";
    err = sqrt( (err1/val2)*(err1/val2) + (val1*err2/(val2*val2))*(val1*err2/(val2*val2)) );
  }
  return err;
}


template <typename G>
G MyPlot::DivideGraphEval(G g, G g2){
  G gr = (G) g->Clone();
  for(int i = 0; i < g->GetN(); ++i){
    double y1 = g->GetPointY(i);
    double y2 = g2->Eval(g->GetPointX(i));
    gr->SetPointY(i, y2 == 0 ? 1 : y1/y2);

    if constexpr (std::is_same<TGraphAsymmErrors, G>::value){
      double yeHigh = g->GetErrorYhigh(i);
      gr->SetPointEYhigh(i, y2 == 0 ? 1 :  yeHigh/y2); // wrong!
      gr->SetPointEYlow(i, y2 == 0 ? 1 :  yeHigh/y2); // wrong!
    }
    else if constexpr (std::is_same<TGraphErrors, G>::value){
      double xe = g->GetErrorX(i);
      double ye = g->GetErrorY(i);
      gr->SetPointError(i, xe, y2 == 0 ? 1 : ye/y2); // wrong!
    }

  }
  return gr;
}

void MyPlot::RemoveErrorX(TGraphAsymmErrors *gr){
    for(int i = 0; i < gr->GetN(); ++i){
        gr->SetPointEXhigh(i, 0);
        gr->SetPointEXlow(i, 0);
    }
}



template <typename G>
G MyPlot::AddGraph(G g, G g2){
  G gr = (G) g->Clone();
  if(g->GetN() != g2->GetN()){
    printf("The two graphs dont have the same number of points...\nUsing Eval function\n");
    // return DivideGraphEval(g, g2);
    return nullptr;
  }
  for(int i = 0; i < g->GetN(); ++i){
    double y1 = g->GetPointY(i);
    double y2 = g2->GetPointY(i);
    gr->SetPointY(i, y1+y2);

    if constexpr (std::is_same<TGraphAsymmErrors, G>::value){
      double yeHigh = g->GetErrorYhigh(i);
      double yeHigh2 = g2->GetErrorYhigh(i);
      gr->SetPointEYhigh(i,yeHigh+yeHigh2);
      double yeLow = g->GetErrorYhigh(i);
      double yeLow2 = g2->GetErrorYhigh(i);
      gr->SetPointEYlow(i, yeLow+yeLow2);
    }
    else if constexpr (std::is_same<TGraphErrors, G>::value){
      double xe = g->GetErrorX(i);
      double ye = g->GetErrorY(i);
      double xe2 = g2->GetErrorX(i);
      double ye2 = g2->GetErrorY(i);
      gr->SetPointError(i, xe + xe2, ye + ye2);
    }

  }
  return gr;
}


template <typename G>
G MyPlot::CutGraph(G g, double min, double max){
  G gr = (G) g->Clone();
  for(int i = g->GetN() - 1; i >= 0; --i){
    double x = g->GetPointX(i);
    if(x < min || x > max){
      gr->RemovePoint(i);
    }
  }
  return gr;

}

template <typename G>
std::array<double, 2> MyPlot::getMinMax(G g, bool excludeZero) {
    constexpr double BIG = 1.e50;
    constexpr double EPS = 1.e-50; // tolerance for "zero"
    
    std::array<double, 2> arr = {BIG, -BIG};

    auto valid = [&](double val) {
        return !excludeZero || std::abs(val) > EPS;
    };

    if constexpr (std::is_base_of_v<TGraph, std::remove_pointer_t<G>>) {
        // Works for TGraph, TGraphErrors, TGraphAsymmErrors
        for (int i = 0; i < g->GetN(); ++i) {
            double x, y;
            g->GetPoint(i, x, y);
            if (valid(y)) {
                if (y < arr[0]) arr[0] = y;
                if (y > arr[1]) arr[1] = y;
            }
        }
    }
    else if constexpr (std::is_base_of_v<TH1, std::remove_pointer_t<G>>) {
        // Works for TH1D, TH1F, etc.
        for (int i = 1; i <= g->GetNbinsX(); ++i) {
            double val = g->GetBinContent(i);
            if (valid(val)) {
                if (val < arr[0]) arr[0] = val;
                if (val > arr[1]) arr[1] = val;
            }
        }
    }
    else {
        static_assert(!sizeof(G*), "Unsupported type passed to getMinMax");
    }

    return arr;
}


template <typename G>
TH1D* MyPlot::RebinGraphToHist(G g, TH1* h){
  G g_clone = (G) g->Clone();
  if(h){
    // multiply by bin width
    for(int i = 0; i < g_clone->GetN(); ++i){
      g_clone->SetPointY(i, g_clone->GetPointY(i)*2*g_clone->GetErrorX(i));
    }
    TH1D* hgr = (TH1D*) h->Clone("hgr");

    for(int i = 1; i <= h->GetNbinsX(); ++i){
      hgr->SetBinContent(i, 0);
      hgr->SetBinError(i, 0);
      float xlow = h->GetBinLowEdge(i);
      float xhigh = xlow + h->GetBinWidth(i);
      for(int j = 0; j < g_clone->GetN(); ++j){
        // if(xlow<100)cout<<g_clone->GetPointX(j)<<"  "<<xlow<<"   "<< xhigh<<endl;
        if(g_clone->GetPointX(j) > xlow && g_clone->GetPointX(j) < xhigh){
          hgr->SetBinContent(i, hgr->GetBinContent(i) + g_clone->GetPointY(j));
          hgr->SetBinError(i, hgr->GetBinError(i) + g_clone->GetErrorY(j));
        }
      }
    }
    hgr->Scale(1, "width");
    return hgr;
  } else {
    cout<<" histo not specified"<<endl;
    std::vector<float> x, y, ye;
    x.push_back(g_clone->GetPointX(0)-(0.5*abs(g_clone->GetPointX(0) - g_clone->GetPointX(1))));
    for(int i = 0; i < g_clone->GetN(); ++i){
      if(i+1 == g_clone->GetN()) x.push_back(g_clone->GetPointX(i)+(0.5*abs(g_clone->GetPointX(i) - g_clone->GetPointX(i-1))));
      else x.push_back(g_clone->GetPointX(i)+(0.5*abs(g_clone->GetPointX(i) - g_clone->GetPointX(i+1))));
      y.push_back(g_clone->GetPointY(i));
      ye.push_back(g_clone->GetErrorY(i));
    }
    TH1D* h_new = new TH1D("h_new", "h_new", x.size() - 1, x.data());
    for(int i = 1; i <= h_new->GetNbinsX(); ++i){
      h_new->SetBinContent(i,y.at(i-1));
      h_new->SetBinError(i,ye.at(i-1));
    }
    return h_new;
  }
}

template <typename G, typename F>
TH1D* MyPlot::RebinGraphToHist(G g, std::vector<F> vec){
  TH1F h("hist", "hist", vec.size() - 1, vec.data());
  return RebinGraphToHist(g, &h);
}


template <typename G>
void MyPlot::NormToInt(G &h, const double xlow, const double xhigh){
  double integral = 0;
  if(xlow >= xhigh){
    integral = h->Integral();
  } else {
    integral = h->Integral(h->GetXaxis()->FindBin(xlow + 0.001), h->GetXaxis()->FindBin(xhigh - 0.001));
  }
  h->Scale(1./integral);
}

template <typename G>
void MyPlot::NormToInt(G *h, const double xlow, const double xhigh){
  double integral = 0;
  if(xlow >= xhigh){
    integral = h->Integral();
  } else {
    integral = h->Integral(h->GetXaxis()->FindBin(xlow + 0.001), h->GetXaxis()->FindBin(xhigh - 0.001));
  }
  h->Scale(1./integral);
}

template <typename G>
void MyPlot::NormToMax(G *h){
  double integral = h->GetMaximum();
  h->Scale(1./integral);
}

TGraph* GetProfileGraphX(TH2 *h, unsigned int reb, TString method){
  TH2D* h2d = (TH2D*) h->Clone("h2d");
  if(reb > 1 ){
    h2d->RebinY(reb);
  }
  std::vector<double> x, y;
  TF1 fgaus("fgaus", "gaus", 0, 1000);
  for( int i = 1; i <= h2d->GetNbinsY(); ++i){
    TH1D* hproj = (TH1D*) h2d->ProjectionX(Form("hProj%i", i), i, i);
    if(hproj->Integral() == 0) continue;
    // fgaus.SetRange()
    if(method.Contains("mean")){
      x.push_back(hproj->GetMean());
    } else {
      hproj->Fit(&fgaus, "MQR0");
      x.push_back(fgaus.GetParameter(1));
    }
    y.push_back(h2d->GetYaxis()->GetBinCenter(i));
  }
  TGraph *gr = new TGraph(x.size(), x.data(), y.data());
  delete h2d;
  return gr;
}

template <typename G>
G* MyPlot::AddFuncAndHist(G *h, TF1 *f, int sign ){

  G* h_new = (G*) h->Clone(Form("%s_add", h->GetName()));
  for(int i = 1; i <= h->GetNbinsX(); ++i){
    double oldCont = h->GetBinContent(i);
    double val = f->Eval(h->GetBinCenter(i));
    double newCont = oldCont + sign*val;
    cout<<h->GetBinCenter(i)<<"   "<<oldCont<<"   "<<newCont<<endl;
    h_new->SetBinContent(i, newCont);
  }
  return h_new;
}

double MyPlot::CountInRange(TH1*h, double start, double end, double &err){
  double val = 0;
  err = 0;
  int binstart = h->FindBin(start + 0.001);
  int binend = h->FindBin(end - 0.001);
  for(int i = binstart; i <= binend; ++i){
    val+=h->GetBinContent(i);
    err+=h->GetBinError(i);
  }
  return val;
}



TString MyPlot::ConvertString(const TString tmp){
  TString tmp2 = tmp;
  // cout<<"string: "<<tmp2<<endl;
  tmp2.ToUpper();
  if(tmp2.EqualTo("PT")){
    return "#it{p}_{T} (GeV/#it{c})";
  }
  else if(tmp2.Contains("MINV")){
    return "#it{m}_{inv} (GeV/#it{c}^{2})";
  }
  else if(tmp2.Contains("ECLUS")){
    return "#it{E}_{clus} (GeV)";
  }
  else if(tmp2.Contains("DN")){
    return "#frac{d}{d#it{N}}";
  }
  else if(tmp2.Contains("CORRECTEDYIELD") || tmp2.EqualTo("CY")){
    return "#frac{1}{2#pi #it{N}_{evt.}} #frac{d^{2}#it{N}}{ #it{p}_{T} d#it{p}_{T} d#it{y} } (GeV/c)^{-2}";
  }
  else if(tmp2.Contains("XSEC")){
    return "#it{E}#frac{d^{3}#it{#sigma}}{d#it{p}^{3}} (pb GeV^{-2} #it{c}^{3})";
  }
  else return tmp;
}





double getRMS(TH1* h = nullptr, double center = -999999){

  if(center == -999999){
    center = h->GetMean();
  }
  double RMS = 0.;
  for(int i = 1; i < h->GetXaxis()->GetNbins(); ++i){
    RMS += h->GetBinContent(i) * pow(h->GetBinCenter(i), 2);
  }
  RMS /= h->Integral();

  return RMS;

}


    #ifndef PADS_H
    #define PADS_H
    //--------------------------------------------------------------------------------------------
    // function to obtain pads for NxM plots
    // argument vecTextSize -> vector in which a scaling factor for the text size for each pad is inserted
    // padsx vector with devisions in x directions
    // padsy vector with devisions in x directions
    // marginx -> Global margin at x-axis
    // marginy -> Global margin at y-axis
    std::vector<TPad*> getPads(std::vector<float> &vecTextSize, std::vector<double> padsx = {0, 1}, std::vector<double> padsy = {0, 1}, const double marginx = 0.01, const double marginy = 0.01, const float marginxRight = 0.003, const float marginyUp = 0.003){
        const float lenghtX = 1 - marginx - marginxRight;
        const float lenghtY = 1 - marginy - marginyUp;
        std::vector<TPad*> vecPads;
        for(int y = (int)padsy.size() - 2; y >= 0; --y){
            for(unsigned int x = 0; x <= padsx.size() - 2; x++){
                float startX = (x == 0 ? 0 : marginx) + padsx[x]*lenghtX;
                float endX = marginx + padsx[x+1]*lenghtX;
                float startY = (y == 0 ? 0 : marginy) + padsy[y]*lenghtY;
                float endY = marginy + padsy[y+1]*lenghtY;

                cout << "startX " << startX << "  endX " << endX << "  startY " << startY << "  endY " << endY << endl;
                cout << "marginx " << marginx << "  std::abs(startX - endX) " << std::abs(startX - endX) << endl;
                cout << "left margin " << ((x == 0 ? marginx/(std::abs(startX - endX)) : 0.001)) << endl;

                TPad *pad = new TPad(Form("pad%i%i", x, y),Form("pad%i%i", x, y),startX, startY ,endX, endY);
                pad->SetLeftMargin(((x == 0 ? marginx/(std::abs(startX - endX)) : 0.001)));
                pad->SetRightMargin((x == (padsx.size() - 1)) ? marginxRight/(std::abs(startX - endX)) : 0.00001);
                pad->SetBottomMargin(y == 0 ? marginy/(std::abs(startY - endY))  : 0.001);
                pad->SetTopMargin((y == (int)padsy.size() - 1) ? marginyUp/(std::abs(startY - endY)) : 0.00001);
                pad->SetTickx();
                pad->SetTicky();
                vecPads.push_back(pad);
                vecTextSize.push_back( 1./((std::abs(startX-endX) * (std::abs(startY-endY)))) );
            }
        }
        return vecPads;
    }

    // Wrapper function for above function.
    // given only the number of pads in x and y direction
    std::vector<TPad*> getPads(std::vector<float> &vecTextSize, const unsigned int npadsx, const unsigned int npadsy, const double marginx = 0.01, const double marginy = 0.01, const float marginxRight = 0.003, const float marginyUp = 0.003){
        std::vector<double> padsx;
        for(unsigned int i = 0; i < npadsx; ++i){
            padsx.push_back(static_cast<double>(i)/static_cast<double>(npadsx));
        }
        padsx.push_back(1);

        std::vector<double> padsy;
        for(unsigned int i = 0; i < npadsy; ++i){
            padsy.push_back(static_cast<double>(i)/static_cast<double>(npadsy));
        }
        padsy.push_back(1);
        return getPads(vecTextSize, padsx, padsy, marginx, marginy, marginxRight, marginyUp);

    }
    #endif




#pragma once
  TObject* GetHistFromFile(TFile *f, TString name, TString cut = "", bool checkOnlyContains = true, TString cfsetting = "", bool debug = false){
    TList *list = f->GetListOfKeys();
    TIter iter(list->MakeIterator());

    TKey* theKey = nullptr;
    TList* fl = nullptr;
    TList *fl2 = nullptr;
    TList *fl3 = nullptr;
    TObject *hist = nullptr;


    while(TObject* obj = iter()){
      theKey = (TKey*)obj;
      if(debug)cout<< "name/type of Key is: "<<theKey->GetName() << " / " << theKey->GetClassName() << endl;
      if(!cfsetting.EqualTo("")){
        if(!((TString) theKey->GetName()).EndsWith("_" + cfsetting)) continue;
      }
      if(debug)cout << "taking list: " << theKey->GetName() << endl;
      fl = (TList*) f->Get(theKey->GetName()); // GammaCalo_ list
      for(Int_t i = 0; i<fl->GetEntries(); i++){
        fl2 = (TList*) fl->At(i);              // CutNr 000... list
        TString dirname = fl2->GetName();
        if(debug)cout<<"dirname: "<<dirname<<endl;
        if(dirname.Contains(cut) || cut.EqualTo("")){
          if(debug)cout<<"cut: "<<cut<<endl;
          for(Int_t j = 0; j<fl2->GetEntries(); j++){
            TList *fl3 = (TList*) fl2->At(j);         // ESD histograms listsW
            if(debug)cout<<"fl3: "<<fl3->GetName()<<endl;
            for(Int_t k = 0; k<fl3->GetEntries(); k++){
              hist = fl3->At(k);
              if(debug)cout<<"hist->GetName(): "<<hist->GetName()<<endl;
              // const char *classname = hist->GetClassName();
              // cout << "classname " << classname << endl;

              if(static_cast<TString>(hist->GetName()).CompareTo(name) == 0 || hist->GetName() == name || (checkOnlyContains && static_cast<TString>(hist->GetName()).Contains(name))){
                  TObject *tmp = hist->Clone(Form("%s_tmp", hist->GetName()));
                  if(hist) delete hist;
                  if(fl2) delete fl2;
                  return tmp;
              }
            }
            // delete fl3;
          }
        }
        delete fl2;
      }
    }
    return nullptr;
  }

