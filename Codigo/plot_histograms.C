void plot_hhit(){
  TFile *histfile = new TFile("./out/histfile.root");
  
  TH1F *hhit_distribution = (TH1F*) histfile -> Get("hhit_distribution");
  TH1F *hhit_muones = (TH1F*) histfile -> Get("hhit_aligned_muon");
  TH1F *hhit_piones = (TH1F*) histfile -> Get("hhit_piones");
  TH1F *hhit_cosmic = (TH1F*) histfile -> Get("hhit_cosmic");
  TH1F *hhit_noise = (TH1F*) histfile -> Get("hhit_noise");
  TH1F *hhit_nomuones = (TH1F*) histfile -> Get("hhit_nomuones");
  TH1F *hhit_otros = (TH1F*) histfile -> Get("hhit_otros");

  gStyle->SetOptStat(0);
  
  hhit_distribution -> SetFillColorAlpha(38, 0.35);
  hhit_muones -> SetLineColor(1);
  hhit_muones -> SetLineWidth(3);
  hhit_piones -> SetLineColor(5);
  hhit_piones -> SetLineWidth(3);
  hhit_cosmic -> SetLineColor(6);
  hhit_cosmic -> SetLineWidth(3);
  hhit_noise -> SetLineColor(46);
  hhit_noise -> SetLineWidth(3);
  hhit_nomuones -> SetLineColor(46);
  hhit_nomuones -> SetLineWidth(3);
  hhit_otros -> SetLineColor(33);
  hhit_otros -> SetLineWidth(3);

  hhit_distribution -> SetXTitle("N#acute{u}mero de hits");
  hhit_distribution -> SetYTitle("N#acute{u}mero de eventos");
  
  auto legend = new TLegend(0.6,0.6,0.9,0.9);
  legend->SetHeader("","C");
  legend->AddEntry(hhit_distribution, "Todos los eventos", "f");
  legend->AddEntry(hhit_muones, "Muones","l");
  // legend->AddEntry(hhit_nomuones, "No Muones","l");
  legend->AddEntry(hhit_piones,"Piones","l");
  legend->AddEntry(hhit_cosmic,"C#acute{o}smicos","l");
  legend->AddEntry(hhit_noise, "Ruido","l");
  legend->AddEntry(hhit_otros, "Otros","l");
  
  TCanvas *c = new TCanvas();
  c -> SetLogy();

  hhit_distribution -> Draw("SAME");
  hhit_cosmic -> Draw("SAME");
  hhit_otros -> Draw("SAME");
  hhit_noise -> Draw("SAME");
  hhit_muones -> Draw("SAME");
  hhit_piones -> Draw("SAME");
  legend->Draw();
  
  c -> SaveAs("images/hist_distribution_all.png");
  c -> Close();
}

void plot_chambers(){
  TFile *histfile = new TFile("./out/histfile.root");
  
  TH2F *hist_ch1 = (TH2F*) histfile -> Get("hist_ch1");
  TH2F *hist_ch42 = (TH2F*) histfile -> Get("hist_ch42");
  TH2F *hist_ch47 = (TH2F*) histfile -> Get("hist_ch47");
  TH2F *hist_ch48 = (TH2F*) histfile -> Get("hist_ch48");

  TH2F* hist_chambers[4] = {hist_ch1, hist_ch42, hist_ch47, hist_ch48};
  int chambNr[4] = {1, 42, 47, 48};
  
  gStyle->SetOptStat(0);
  gStyle->SetLabelSize(0.25, "XY");

  TCanvas *c = new TCanvas("c", "", 600, 500);
  c->SetBorderSize(5);
  c->Divide(2, 2);
  c -> SetRealAspectRatio(1);

  for (int i = 0; i < 4; i++){
    c -> cd(i+1);
    gStyle->SetTitleFontSize(0.08);
    double margin = 0.15;
    gPad->SetLeftMargin(margin +0.05);
    gPad->SetRightMargin(margin - 0.1);
    gPad->SetBottomMargin(margin);
    gPad->SetTopMargin(margin);
    
    hist_chambers[i] -> SetMinimum(0);
    hist_chambers[i] -> SetTitle(Form("C#acute{a}mara %d", chambNr[i]));
    hist_chambers[i] -> SetXTitle("X (cm)");
    hist_chambers[i] -> SetYTitle("Y (cm)");
    hist_chambers[i] -> GetXaxis() -> SetNdivisions(505);
    
    // gStyle->SetLabelSize(0.1, "XY");
    hist_chambers[i] -> GetYaxis() -> SetNdivisions(505);
    hist_chambers[i] -> GetXaxis() -> SetLabelSize(0.07);
    hist_chambers[i] -> GetYaxis() -> SetLabelSize(0.07);
    hist_chambers[i] -> GetXaxis() -> SetTitleSize(0.07);
    hist_chambers[i] -> GetYaxis() -> SetTitleSize(0.07);
    hist_chambers[i] -> SetTickLength(0.08);
    // hist_chambers[i] -> SetTickWidth(0.08);
    // hist_chambers[i] -> SetTitleSize(0.14);
    // hist_chambers[i] -> SetLabelSize(50);

    hist_chambers[i] -> Draw("SAME");
  }

  c -> SaveAs("./images/chambers.png");
  c -> Close();
}

void plot_hit_area(){
  TFile *histfile = new TFile("./out/histfile.root");

  TH2F *histxy = (TH2F*) histfile -> Get("histxy");
  TH2F *hist_hit_area = (TH2F*) histfile -> Get("hhit_area");
  TH2F *hist_hit_area_zoom = (TH2F*) histfile -> Get("hhit_area_zoom");

  TLine *min_hit = new TLine(30, 0, 30, 15);
  TLine *quotient = new TLine(30, 15, 80, 40);
  TLine *max_area = new TLine(80, 40, 150, 40);
  TLine *max_hit = new TLine(150, 0, 150, 40);

  TLine *all_lines[4] = {min_hit, quotient, max_area, max_hit};
  

  hist_hit_area -> SetXTitle("N#acute{u}mero de hits");
  hist_hit_area -> SetYTitle("#acute{A}rea cubierta (cm^{2})");
  hist_hit_area -> SetZTitle("N#acute{u}mero de eventos");

  hist_hit_area_zoom -> SetXTitle("N#acute{u}mero de hits");
  hist_hit_area_zoom -> SetYTitle("#acute{A}rea cubierta (cm^{2})");
  hist_hit_area_zoom -> SetZTitle("N#acute{u}mero de eventos");

  gStyle->SetOptStat(0);
  
  TCanvas *c1 = new TCanvas();
  gPad->SetLeftMargin(0.15);
  gPad->SetRightMargin(0.15);
  c1 -> SetLogz();

  hist_hit_area -> Draw("COLZ");

  c1 -> SaveAs("./images/hhit_area.png");
  c1 -> Close();


  TCanvas *c2 = new TCanvas();
  gPad->SetLeftMargin(0.15);
  gPad->SetRightMargin(0.15);
  c2 -> SetLogz();

  hist_hit_area_zoom -> Draw("COLZ");

  for (int i= 0; i < 4; i++){
    all_lines[i] -> SetLineColor(2);
    all_lines[i] -> SetLineWidth(2);
    all_lines[i] -> Draw();
  }

  c2 -> SaveAs("./images/hhit_area_zoom_marked.png");
  c2 -> Close();
}

void plot_slopes(){
  TFile *histfile = new TFile("./out/histfile.root");
  
  TH1F *hist_mx = (TH1F*) histfile -> Get("hist_mx");
  TH1F *hist_my = (TH1F*) histfile -> Get("hist_my");
  TH1F *hist_theta = (TH1F*) histfile -> Get("hist_theta");
  
  hist_mx -> SetXTitle("Pendiente mx");
  hist_mx -> SetYTitle("N#acute{u}mero de eventos");
  hist_my -> SetXTitle("Pendiente my");
  hist_my -> SetYTitle("N#acute{u}mero de eventos");
  hist_theta -> SetXTitle("#theta (#circ)");
  hist_theta -> SetYTitle("N#acute{u}mero de eventos");
  
  gStyle->SetOptStat(0);
  TCanvas *c1 = new TCanvas();
  // c1 -> SetLogy();
  
  hist_mx -> Draw();
  c1 -> SaveAs("images/hist_mx.png");
  c1 -> Close();
  
  TCanvas *c2 = new TCanvas();
  // c2 -> SetLogy();
  
  hist_my -> Draw();
  c2 -> SaveAs("images/hist_my.png");
  c2 -> Close();
  
  TCanvas *c3 = new TCanvas();
  gPad->SetLeftMargin(0.15);
  c3 -> SetLogy();
  hist_theta -> Draw();
  
  c3 -> SaveAs("images/hist_theta.png");
  c3 -> Close();
}

void plot_histograms(){
  
  plot_hhit();
  plot_chambers();
  plot_hit_area();
  plot_slopes();
}
