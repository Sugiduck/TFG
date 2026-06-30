void noise_vs_cosmic(std::string dataset = "60GeV_sample"){
  // BEGIN
  std::string datafilename = "./data/Pi_" + dataset + ".root";
  // std::string calcfilename = "./out/calcfile_" + dataset + ".root";

  TFile *datafile = new TFile(datafilename.c_str());
  // TFile *calcfile = new TFile(calcfilename.c_str(), "update");
  TFile *elistfile = new TFile("./out/elistfile.root", "update");
  TFile *histfile = new TFile("./out/histfile.root", "update");
  
  TTree *dhcal = (TTree*) datafile -> Get("DHCAL");
  // TTree *calc = new TTree("calc", "");

  TEntryList *elist = (TEntryList*) elistfile -> Get(("noise_cosmic_elist_" + dataset).c_str());

  int const NChambers = 48; // Número de cámaras
  int const grn = 96;       // Granularidad
  int const maxNhit = 2000;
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

  double mx, nx, my, ny;
  int ifail;
  int graph_length;
  TGraph *grzx = new TGraph();
  TGraph *grzy = new TGraph();

  TH1F *hhit_cosmic = new TH1F("hhit_cosmic", "", 250, 0, 1500);
  TH1F *hhit_noise = new TH1F("hhit_noise", "", 250, 0, 1500);
  
  TEntryList *cosmic_elist = new TEntryList();
  TEntryList *noise_elist = new TEntryList();

  // PROCESS
  int nentries = elist -> GetN();
  for (int i_entry = 0; i_entry < nentries; i_entry++){
    int i_event = elist -> GetEntry(i_entry);
    if (i_entry % 1000 == 0) cout << i_entry << " " << i_event << endl;
    dhcal -> GetEntry(i_event);

    graph_length = 0;
    grzx = new TGraph();
    grzy = new TGraph();

    for (int i_hit = 0; i_hit < Nhit; i_hit++){
      grzx -> SetPoint(graph_length, double (DHCALEvent_K[i_hit]), double (DHCALEvent_I[i_hit]) );
      grzy -> SetPoint(graph_length, double (DHCALEvent_K[i_hit]), double (DHCALEvent_J[i_hit]) );
      graph_length++;
    }

    grzy -> LeastSquareLinearFit(graph_length, ny, my, ifail, 1, 48);
    grzx -> LeastSquareLinearFit(graph_length, nx, mx, ifail, 1, 48);
    
    graph_length = 0;
    grzx = new TGraph();
    grzy = new TGraph();
    
    for (int i_hit = 0; i_hit < Nhit; i_hit++){
      double errx = DHCALEvent_I[i_hit] - nx - mx*DHCALEvent_K[i_hit];
      double erry = DHCALEvent_J[i_hit] - ny - my*DHCALEvent_K[i_hit];
      double err = errx*errx + erry*erry;
      
      if (err > 22) continue;
      
      grzx -> SetPoint(graph_length, double (DHCALEvent_K[i_hit]), double (DHCALEvent_I[i_hit]) );
      grzy -> SetPoint(graph_length, double (DHCALEvent_K[i_hit]), double (DHCALEvent_J[i_hit]) );
      graph_length++;
    }

    if (graph_length < 4){
      hhit_noise -> Fill(Nhit);
      noise_elist -> Enter(i_event);
      continue;
    }

    // Calculo la suma de los cuadrados de las distancias de cada punto al ajuste.
    double rms_x = grzx -> GetRMS(2);
    double rms_y = grzy -> GetRMS(2);
    double R_x = grzx -> GetCorrelationFactor();
    double R_y = grzy -> GetCorrelationFactor();
    double mean_err2 = rms_x*rms_x*(1 - R_x*R_x) + rms_y*rms_y*(1 - R_y*R_y);
    
    if (mean_err2 < 10){
      hhit_cosmic -> Fill(Nhit);
      cosmic_elist -> Enter(i_event);
      continue;
    }
    
    hhit_noise -> Fill(Nhit);
    noise_elist -> Enter(i_event);

  }

  // TERMINATE
  cout << endl << "Seleccion terminada" << endl;

  cout << endl << "Hay " <<  dhcal -> GetEntries() << " entradas en total." << endl;
  cout << "Hay " << elist -> GetN() << " otros eventos" << endl;
  cout << "Hay " << cosmic_elist -> GetN() << " cosmicos" << endl;  
  cout << "Hay " << noise_elist -> GetN() << " ruidos" << endl;  

  elistfile -> cd();
  cosmic_elist -> Write(("cosmic_elist_" + dataset).c_str(), TObject::kOverwrite);
  noise_elist -> Write(("noise_elist_" + dataset).c_str(), TObject::kOverwrite);
  
  histfile -> cd();
  hhit_cosmic -> Write("hhit_cosmic", TObject::kOverwrite);
  hhit_noise -> Write("hhit_noise", TObject::kOverwrite);

}