void event_display(std::string dataset = "60GeV_sample"){
  std::string datafilename = "./data/Pi_" + dataset + ".root";

  TFile *datafile = new TFile(datafilename.c_str());
  TFile *elistfile = new TFile("./out/elistfile.root", "update");
  
  TTree *dhcal = (TTree*) datafile -> Get("DHCAL");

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

  TH3F *hist3[9];
  TCanvas *c = new TCanvas("c", "", 800, 800);
  c -> Divide(3,3);

  /*
  EDITAR AQUÍ: Aquí seleccionar la elist necesaria.
  */

  // TEntryList *elist = (TEntryList*) elistfile -> Get(("muon_elist_" + dataset).c_str());
  // TEntryList *elist = (TEntryList*) elistfile -> Get(("pion_elist_" + dataset).c_str());
  // TEntryList *elist = (TEntryList*) elistfile -> Get(("cosmic_elist_" + dataset).c_str());
  // TEntryList *elist = (TEntryList*) elistfile -> Get(("noise_elist_" + dataset).c_str());
  // TEntryList *elist = (TEntryList*) elistfile -> Get(("otros_elist_" + dataset).c_str());
  TEntryList *elist = (TEntryList*) elistfile -> Get(("aligned_muon_elist_" + dataset).c_str());

  // dhcal -> Draw(">>all_elist", "Nhit > 0", "entrylist"); // "entrylist" es la opcion.
  // TEntryList *elist = (TEntryList*)gDirectory->Get("all_elist");

  /*
  FIN.
  */

  int nentries = elist -> GetN();
  cout << "Hay " << nentries << " de " << dhcal -> GetEntries() << " entradas seleccionadas" << endl;

  TRandom2 *rand = new TRandom2(0);
  double a[9];
  for (int i = 0; i < 9; i++) a[i] = nentries*(rand -> Rndm());
  sort(a, a + 9);
  int sel_ev = TMath::FloorNint(a[0]);

  int k_sel_ev = 0;
  for (int i = 0; i < 9; i++){
    int nentry = elist -> GetEntry(a[i]);
    dhcal -> GetEntry(nentry);
    
    hist3[i] = new TH3F(Form("hist3_%d", i), Form("Evento %d", nentry), 50, 0, 50, 100, 0, 100, 100, 0, 100);
    
    for (int j = 0; j < Nhit; j++){
      hist3[i] -> Fill(DHCALEvent_K[j], DHCALEvent_I[j], DHCALEvent_J[j]);
    }
    
    c -> cd(i + 1);
    hist3[i] -> Draw();
  }

}
