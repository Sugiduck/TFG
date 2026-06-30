void eficiencia_multiplicidad(std::string dataset = "60GeV_sample"){
  // Begin
  std::string datafilename = "./data/Pi_" + dataset + ".root";
  std::string calcfilename = "./out/calcfile_" + dataset + ".root";
  TFile *datafile = new TFile(datafilename.c_str());
  TFile *calcfile = new TFile(calcfilename.c_str());
  TFile *elistfile = new TFile("./out/elistfile.root");
  TFile *histfile = new TFile("./out/histfile.root", "update");
  
  TTree *dhcal = (TTree*) datafile -> Get("DHCAL");
  TTree *clust = (TTree*) calcfile -> Get("clust");

  TEntryList *elist = (TEntryList*) elistfile -> Get(("aligned_muon_elist_" + dataset).c_str());

  int const NChambers = 48; // Número de cámaras
  int const grn = 96;       // Granularidad
  int const maxNhit = 5000;
  int runNr, eventNr;
  int Nhit;

  dhcal -> SetBranchAddress("runNr", &runNr);
  dhcal -> SetBranchAddress("eventNr", &eventNr);
  dhcal -> SetBranchAddress("Nhit", &Nhit);

  int nClusters;
  double cxs[NChambers];
  double cys[NChambers];
  int event_mult[NChambers];
  
  clust -> SetBranchAddress("runNr", &runNr);
  clust -> SetBranchAddress("eventNr", &eventNr);
  clust -> SetBranchAddress("nCluster", &nClusters);
  clust -> SetBranchAddress("cxs", &cxs);
  clust -> SetBranchAddress("cys", &cys);
  clust -> SetBranchAddress("multiplicidad", &event_mult);

  double ef[NChambers];
  double chamb_mult[NChambers];
  for (int k = 0; k < NChambers; k++){
    ef[k] = 0.;
    chamb_mult[k] = 0.;
  }

  // TH1F *hist_ef = new TH1F("hist_ef", "", NChambers, 0, NChambers);
  TH1F *hist_mult = new TH1F("hist_mult", "", 30, 0, 30);

  // PROCESS
  int nentries = elist -> GetN();
  for (int i_entry = 1; i_entry < nentries; i_entry++){
    if (i_entry%1000 == 0) cout << "Procesando entrada " << i_entry << endl;
    
    int i_event = elist -> GetEntry(i_entry);
    dhcal -> GetEntry(i_event);
    clust -> GetEntry(i_entry);

    for (int k = 0; k < NChambers; k++){
      if (cxs[k] == 0) continue;
      ef[k]++;
      chamb_mult[k] += event_mult[k];
      hist_mult -> Fill(event_mult[k]);
    }

  }

  // TERMINATE
  double mean_ef = 0.;
  double mean_mult = 0.;
  for (int k = 0; k < NChambers; k++){
    chamb_mult[k] = chamb_mult[k] / ef[k];
    mean_mult += chamb_mult[k];
    
    ef[k] = ef[k] / nentries;
    mean_ef += ef[k];
  }
  mean_ef = mean_ef / NChambers;
  mean_mult = mean_mult / NChambers;

  cout << endl;
  cout << "Eficiencia media: " << mean_ef << endl;
  cout << "Multiplicidad media: " << mean_mult << endl;
  cout << endl;

  // Voy  a guardarlo en csv:
  fstream file_ef;
  std::string effilename = "./out/ef_mult_" + dataset + ".txt";
  remove(effilename.c_str());
  file_ef.open(effilename.c_str(), ios::out | ios::app);

  file_ef << "NChamber" << " " << "Eficiency" << " " << "Multiplicity" << endl;
  for (int k = 0; k < NChambers; k++){
    file_ef << k+1 << " " << ef[k] << " " << chamb_mult[k] << endl;
  }

  histfile -> cd();
  hist_mult -> Write("hist_mult", TObject::kOverwrite);

}