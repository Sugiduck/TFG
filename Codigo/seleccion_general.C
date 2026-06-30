void seleccion_general(std::string dataset = "60GeV_sample"){
  std::string datafilename = "./data/Pi_" + dataset + ".root";
  std::string calcfilename = "./out/calcfile_" + dataset + ".root";

  TFile *datafile = new TFile(datafilename.c_str());
  TFile *calcfile = new TFile(calcfilename.c_str(), "update");
  TFile *elistfile = new TFile("./out/elistfile.root", "update");
  TFile *histfile = new TFile("./out/histfile.root", "update");
  
  TTree *dhcal = (TTree*) datafile -> Get("DHCAL");
  TTree *calc = new TTree("calc", "");
  
  int const NChambers = 48; // Número de cámaras
  int const grn = 96;       // Granularidad
  int const maxNhit = 5000;
  int runNr, eventNr;
  int Nhit;
  Int_t DHCALEvent_I[maxNhit];
  Int_t DHCALEvent_J[maxNhit];
  Int_t DHCALEvent_K[maxNhit];

  dhcal -> SetBranchAddress("runNr", &runNr);
  dhcal -> SetBranchAddress("eventNr", &eventNr);
  dhcal -> SetBranchAddress("Nhit", &Nhit);
  dhcal -> SetBranchAddress("DHCALEvent.I", &DHCALEvent_I);
  dhcal -> SetBranchAddress("DHCALEvent.J", &DHCALEvent_J);
  dhcal -> SetBranchAddress("DHCALEvent.K", &DHCALEvent_K);
  
  int z[NChambers];
  int xy[grn][grn];
  int gap;
  int max_gap;
  
  double area;
  double area_per_hit; // Densidad transversal
  double densidad;  // Densidad Longitudinal
  
  calc -> Branch("runNr", &runNr);
  calc -> Branch("eventNr", &eventNr);
  calc -> Branch("area", &area);
  calc -> Branch("densidad", &densidad);
  
  // Histogramas que se van a rellenar:
  TH2F *hist_ch1 = new TH2F("hist_ch1", "", 96, 1, 97, 96, 1, 97);
  TH2F *hist_ch42 = new TH2F("hist_ch42", "", 96, 1, 97, 96, 1, 97);
  TH2F *hist_ch47 = new TH2F("hist_ch47", "", 96, 1, 97, 96, 1, 97);
  TH2F *hist_ch48 = new TH2F("hist_ch48", "", 96, 1, 97, 96, 1, 97);
  
  TH1F *hhit_distribution = new TH1F("hhit_distribution","", 250, 0, 1500);
  TH1F *hhit_muones = new TH1F("hhit_muones", "", 250, 0, 1500);
  TH1F *hhit_piones = new TH1F("hhit_piones", "", 250, 0, 1500);
  TH1F *hhit_nomuones = new TH1F("hhit_nomuones", "", 250, 0, 1500);
  TH1F *hhit_noise_cosmic = new TH1F("hhit_noise_cosmic", "", 250, 0, 1500);
  TH1F *hhit_otros = new TH1F("hhit_otros", "", 250, 0, 1500);
  
  TH2F *hhit_area = new TH2F("hhit_area", "", 140, 0, 1400, 200, 0, 600);
  TH2F *hhit_area_zoom = new TH2F("hhit_area_zoom", "", 125, 0, 250, 75, 0, 150);
  TH1F *hist_densidad = new TH1F("hist_densidad", "", 100, 0, 50);
  TH1F *hist_area_per_hit = new TH1F("hist_area_per_hit", "", 200, 0, 600);
  TH2F *hist_xy = new TH2F("hist_xy", "Plano XY", 100, 0, 100, 100, 0, 100);
  
  // 
  TEntryList *muon_elist = new TEntryList();
  TEntryList *pion_elist = new TEntryList();
  TEntryList *noise_cosmic_elist = new TEntryList();
  TEntryList *otros_elist = new TEntryList();
  
  // PROCESS
  // Bucle sobre todos los sucesos.
  int nevents = dhcal -> GetEntries();
  for (int i_event = 0; i_event < nevents; i_event++){
    if (i_event%1000 == 0) cout << "Procesando entrada " << i_event << endl;
    dhcal -> GetEntry(i_event);
    
    if (Nhit > maxNhit) continue;
    
    for (int i = 0; i < grn; i++){
      for (int j = 0; j < grn; j++){
        xy[i][j] = 0;
      }
    }
    
    for (int k = 0; k < NChambers; k++) z[k] = 0;
    
    for (int i_hit = 0; i_hit < Nhit; i_hit++){
      int px = DHCALEvent_I[i_hit];
      int py = DHCALEvent_J[i_hit];
      int pz = DHCALEvent_K[i_hit];
    
      xy[px -1][py -1] = 1;
      z[pz -1] = 1;
      
      hist_xy -> Fill(px, py);
      if (pz == 1) hist_ch1 -> Fill(px, py);
      if (pz == 42) hist_ch42 -> Fill(px, py);
      if (pz == 47) hist_ch47 -> Fill(px, py);
      if (pz == 48) hist_ch48 -> Fill(px, py);
    }
    
    // Cálculo de la densidad.
    densidad = 0;
    for (int k = 0; k < NChambers; k++){
      if (z[k] == 1) densidad++;
    }
    densidad = Nhit/densidad;
    
    // Número de hits en:
    int sum1 = z[0] + z[1];   // Dos primeras GRPCs.
    int sum3 = z[45] + z[46] + z[47]; // Tres últimas GRPCs.
    
    // Cálculo del max gap.
    int gap = 0;
    int max_gap = 0;
    for (int k = 0; k < NChambers; k++)
    {
      if (z[k] == 0) gap++;
      else {if (max_gap < gap) max_gap = gap; gap = 0;}
    }
    
    // Cálculo del área.
    area = 0;
    for (int i = 0; i < grn; i++){
      for (int j = 0; j < grn; j++){
        if (xy[i][j] == 1) area++;
      }
    }
    area_per_hit = double(area)/double(Nhit);
    
    // Relleno unos cuantos histogramas.
    hhit_distribution -> Fill(Nhit);
    
    hhit_area -> Fill(Nhit, area);
    hhit_area_zoom -> Fill(Nhit, area);
    hist_densidad -> Fill(densidad);
    hist_area_per_hit -> Fill(area_per_hit);
    
    // Clasificación de partículas
    if (sum1 > 0 && sum3 > 0 && max_gap < 3 && densidad < 5){
      muon_elist -> Enter(i_event);
      hhit_muones -> Fill(Nhit);
      continue;
    }
    hhit_nomuones -> Fill(Nhit);
    
    if (densidad > 5 && area > 150 && area_per_hit < 0.5){
      pion_elist -> Enter(i_event);
      hhit_piones -> Fill(Nhit);
      continue;
    }
    
    if (densidad < 5){
      noise_cosmic_elist -> Enter(i_event);
      hhit_noise_cosmic -> Fill(Nhit);
      continue;
    }
    
    otros_elist -> Enter(i_event);
    hhit_otros -> Fill(Nhit);
  }
  
  // TERMINATE
  cout << endl << "Seleccion terminada" << endl;

  cout << endl << "Hay " <<  dhcal -> GetEntries() << " entradas en total." << endl;
  cout << "Hay " << muon_elist -> GetN() << " posibles muones." << endl;
  cout << "Hay " << pion_elist -> GetN() << " posibles piones." << endl;
  cout << "Hay " << noise_cosmic_elist -> GetN() << " posibles ruidos o cosmicos" << endl;
  cout << "Hay " << otros_elist -> GetN() << " otros sucesos" << endl;
  
  // 
  elistfile -> cd();
  muon_elist -> Write(("muon_elist_" + dataset).c_str(), TObject::kOverwrite);
  pion_elist -> Write(("pion_elist_" + dataset).c_str(), TObject::kOverwrite);
  noise_cosmic_elist -> Write(("noise_cosmic_elist_" + dataset).c_str(), TObject::kOverwrite);
  otros_elist -> Write(("otros_elist_" + dataset).c_str(), TObject::kOverwrite);
  
  calcfile -> cd();
  calc -> Write("calc", TObject::kOverwrite);
  
  histfile -> cd();
  hist_ch1 -> Write("hist_ch1", TObject::kOverwrite);
  hist_ch42 -> Write("hist_ch42", TObject::kOverwrite);
  hist_ch47 -> Write("hist_ch47", TObject::kOverwrite);
  hist_ch48 -> Write("hist_ch48", TObject::kOverwrite);
  
  hhit_distribution -> Write("hhit_distribution", TObject::kOverwrite);
  hhit_distribution -> Write(("hist_hit_all_" + dataset).c_str(), TObject::kOverwrite);
  hhit_muones -> Write("hhit_muones", TObject::kOverwrite);
  hhit_piones -> Write("hhit_piones", TObject::kOverwrite);
  hhit_nomuones -> Write("hhit_nomuones", TObject::kOverwrite);
  hhit_noise_cosmic -> Write("hhit_noise_cosmic", TObject::kOverwrite);
  hhit_otros -> Write("hhit_otros", TObject::kOverwrite);
  
  hhit_area -> Write("hhit_area", TObject::kOverwrite);
  hhit_area_zoom -> Write("hhit_area_zoom", TObject::kOverwrite);
  hist_densidad -> Write("hist_densidad", TObject::kOverwrite);
  hist_area_per_hit -> Write("hist_area_per_hit", TObject::kOverwrite);
  hist_xy -> Write("hist_xy", TObject::kOverwrite); 
}
