int const NChambers=48; // Total number of chambers.
int const grn = 96;
int const NN[6][3] = {{1,0,0}, {0,1,0}, {-1,0,0}, {0,-1,0}, {0,0,1}, {0,0,-1}}; // Nearest Neighbours.
int const maxNhit=2000;

struct Cluster{
  double cx[NChambers];
  double cy[NChambers];
  int hit_count[NChambers]; // Ayuda a saber donde no hay clusters, y también a calcular la multiplicidad.
  int length = 0;
  
  void reset(){
    length = 0;
    for (int k = 0; k < NChambers; k++)
    {
      cx[k] = 0;
      cy[k] = 0;
      hit_count[k] = 0;
    }
  }
};

// depth-first search algorithm.
void visitar_hit(int i, int j, int k, int zxy[NChambers][grn][grn], Cluster &cluster){
  zxy[k][i][j] = 0;
  
  if (cluster.hit_count[k] == 0) cluster.length++;
  
  cluster.cx[k] += i + 1;
  cluster.cy[k] += j + 1;
  cluster.hit_count[k]++;
  
  for (int p = 0; p < 6; p++)
  {
    int pi = i + NN[p][0];
    int pj = j + NN[p][1];
    int pk = k + NN[p][2];
    
    if (
      0 < pi && pi < 96 &&
      0 < pj && pj < 96 &&
      0 < pk && pk < 48
    )
    {
    if (zxy[pk][pi][pj] == 1)
    {
      visitar_hit(pi, pj, pk, zxy, cluster);
    }
    }
  }
}


void clusterizacion(std::string dataset = "60GeV_sample"){
  // BEGIN
  int start_begin = clock();
  
  std::string datafilename = "./data/Pi_" + dataset + ".root";
  std::string calcfilename = "./out/calcfile_" + dataset + ".root";

  TFile *datafile = new TFile(datafilename.c_str());
  TFile *elistfile = new TFile("./out/elistfile.root", "update");
  TTree *dhcal = (TTree*) datafile -> Get("DHCAL");
  
  TFile *calcfile = new TFile(calcfilename.c_str(), "update");
  TTree *clust = new TTree("clust", "");

  TEntryList *elist = (TEntryList*) elistfile -> Get(("muon_elist_" + dataset).c_str());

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

  double z[NChambers];
  int zxy[NChambers][grn][grn];

  int nClusters;
  vector<Cluster> clusters;
  Cluster cluster;

  double mx, nx, my, ny;
  int ifail;
  int graph_length;
  TGraph *grzx = new TGraph();
  TGraph *grzy = new TGraph();
  double theta;

  double cxs[NChambers];
  double cys[NChambers];
  int multiplicidad[NChambers];
  int max_gap;

  clust -> Branch("runNr", &runNr);
  clust -> Branch("eventNr", &eventNr);
  clust -> Branch("nCluster", &graph_length);
  clust -> Branch("cxs", cxs, "cxs[48]/D");
  clust -> Branch("cys", cys, "cys[48]/D");
  clust -> Branch("mx", &mx);
  clust -> Branch("my", &my);
  clust -> Branch("nx", &nx);
  clust -> Branch("ny", &ny);
  clust -> Branch("multiplicidad", multiplicidad, "multiplicidad[48]/I");

  TFile *histfile = new TFile("./out/histfile.root", "update");
  TH1F *hhit_goodmuon = new TH1F("hhit_goodmuon", "", 250, 0, 1500);
  TH1F *hhit_aligned_muon = new TH1F("hhit_aligned_muon", "", 250, 0, 1500);

  TH1F *hist_mx = new TH1F("hist_mx", "", 100, -0.45, 0.45);
  TH1F *hist_my = new TH1F("hist_my", "", 100, -0.45, 0.45);
  TH1F *hist_theta = new TH1F("hist_theta", "", 99, 0, 33);

  TEntryList *aligned_muon_elist = new TEntryList();

  // PROCESS
  int start_process = clock();
  cout << "Setup time: " << double (start_process - start_begin) / CLOCKS_PER_SEC << endl;

  int nentries = elist -> GetN();
  for (int i_entry = 0; i_entry < nentries; i_entry++){
    if (i_entry % 1000 == 0) cout << "Processing entry "<< i_entry << endl;

    int i_event = elist -> GetEntry(i_entry);
    dhcal -> GetEntry(i_event);

    // Inicializamos a 0
    for (int k = 0; k < NChambers; k++)
    {
      z[k] = 0;
      multiplicidad[k] = 0;
      for (int i = 0; i < grn; i++)
      {
        for (int j = 0; j < grn; j++)
        {
          zxy[k][i][j] = 0;
        }
      }
    }

    // Rellenamos el mapa de hits
    for (int i_hit = 0; i_hit < Nhit; i_hit++)
    {
      int pi = DHCALEvent_I[i_hit] - 1;
      int pj = DHCALEvent_J[i_hit] - 1;
      int pk = DHCALEvent_K[i_hit] - 1;
      
      z[pk] = 1;
      zxy[pk][pi][pj] = 1;
    }

    // Procedemos a crear los clusteres.
    nClusters = 0;
    clusters.clear();
    for (int i_hit = 0; i_hit < Nhit; i_hit++)
    {
      int pi = DHCALEvent_I[i_hit] - 1;
      int pj = DHCALEvent_J[i_hit] - 1;
      int pk = DHCALEvent_K[i_hit] - 1;
      
      if (zxy[pk][pi][pj] == 1)
      {
        // Solo entrara aqui si el hit no ha sido añadido ya a un cluster.
        
        visitar_hit(pi, pj, pk, zxy, cluster);
        
        for (int k = 0; k < NChambers; k++){
          if (cluster.hit_count[k] != 0){
            cluster.cx[k] = cluster.cx[k] / cluster.hit_count[k];
            cluster.cy[k] = cluster.cy[k] / cluster.hit_count[k];
          }
        }
        
        clusters.push_back(cluster);
        cluster.reset();
        
        nClusters++;
      }
    }

    // Comienzan los duelos de clusteres.
    sort(clusters.begin(), clusters.end(), [](const Cluster& a, const Cluster& b){return a.length > b.length;});

    for (int k = 0; k < NChambers; k++) multiplicidad[k] = 0;

    // Creo TGraphs para hacer ajustes lineales y ver si los clusteres son compatibles.
    graph_length = 0;
    grzx = new TGraph();
    grzy = new TGraph();
    for (Cluster c: clusters){
      if (c.length > 3){
        for (int k = 0; k < NChambers; k++)
        {
          if (c.hit_count[k] != 0){
            grzx -> SetPoint(graph_length, double (k + 1), c.cx[k]); // Seguro del +1?
            grzy -> SetPoint(graph_length, double (k + 1), c.cy[k]);
            graph_length++;
          }
        }
        
        // Calculo la media de las distancias al cuadrado de cada punto al ajuste.
        double rms_x = grzx -> GetRMS(2);
        double rms_y = grzy -> GetRMS(2);
        double R_x = grzx -> GetCorrelationFactor();
        double R_y = grzy -> GetCorrelationFactor();
        double mean_err2 = rms_x*rms_x*(1 - R_x*R_x) + rms_y*rms_y*(1 - R_y*R_y);
        

        if (mean_err2 > 1){
          // Se rechaza el cluster.
          for (int i_chit = 0; i_chit < c.length; i_chit++){
            graph_length--;
            grzx -> RemovePoint(graph_length);
            grzy -> RemovePoint(graph_length);
          }
        }
        else{for (int k = 0; k < NChambers; k++) multiplicidad[k] += c.hit_count[k];}
      }
      else{break;}
    }

    // Cálculo del nuevo ajuste
    grzy -> LeastSquareLinearFit(graph_length, ny, my, ifail, 1, 48);
    grzx -> LeastSquareLinearFit(graph_length, nx, mx, ifail, 1, 48);

    // Se continúa con los clusteres de menor longitud.
    for (Cluster c: clusters){
      if (c.length < 4){
        double sum = 0;
        for (int k = 0; k < NChambers; k++)
        {
          if (c.hit_count[k] != 0){
            double errx = c.cx[k] - nx - mx*(k + 1);
            double erry = c.cy[k] - ny - my*(k + 1);
            
            sum += errx*errx + erry*erry;
          }
        }
        double mean_err2 = sum / c.length;
        
        if (mean_err2 < 1) {
          for (int k = 0; k < NChambers; k++)
          {
            if (c.hit_count[k] != 0){
              grzx -> SetPoint(graph_length, double (k + 1), c.cx[k]);
              grzy -> SetPoint(graph_length, double (k + 1), c.cy[k]);
              graph_length++;
              multiplicidad[k] += c.hit_count[k];
            }
          }
        }
      }
    }

    // Cálculo final de la trayectoria y el ángulo theta
    grzx -> LeastSquareLinearFit(graph_length, nx, mx, ifail, 1, 48);
    grzy -> LeastSquareLinearFit(graph_length, ny, my, ifail, 1, 48);
    theta = TMath::ATan(TMath::Sqrt(mx*mx + my*my)/2.8);
    theta = 360.*theta/(2.8*TMath::Pi());

    // Preparamos para guardar los datos en el TTree.
    for (int k = 0; k < NChambers; k++){
      cxs[k] = 0;
      cys[k] = 0;
    }
    
    double *Z = grzx -> GetX();
    double *X = grzx -> GetY();
    double *Y = grzy -> GetY();

    // Solo se guarda el último cluster que cayó en cada cámara.
    for (int i_graph = 0; i_graph < graph_length; i_graph++){
      cxs[int(Z[i_graph]) -1] = X[i_graph];
      cys[int(Z[i_graph]) -1] = Y[i_graph];
    }
    
    // Calculamos el nuevo max_gap.
    max_gap = 0;
    int gap = 0;
    for (int k = 0; k < NChambers; k++){
      if (cxs[k] == 0){
        gap++;
        if (gap > max_gap) max_gap = gap;
      }
      else {gap = 0;}
    }

    hist_mx -> Fill(mx);
    hist_my -> Fill(my);
    hist_theta -> Fill(theta);

    if (max_gap < 4 && theta < 12){
      aligned_muon_elist -> Enter(i_event);
      hhit_aligned_muon -> Fill(Nhit);
    }

    // Guardamos en el TTree.
    clust -> Fill();
  }
  int end = clock();

  // TERMINATE
  cout << "Process time: " << double(end - start_process)/CLOCKS_PER_SEC << endl;

  cout << "Hay " << elist -> GetN() << " posibles muones." << endl;
  cout << "Hay " << aligned_muon_elist -> GetN() << " muones alineados con el haz." << endl;

  calcfile -> cd();
  clust -> Write("clust", TObject::kOverwrite);

  elistfile -> cd();
  aligned_muon_elist -> Write(("aligned_muon_elist_" + dataset).c_str(), TObject::kOverwrite);

  histfile -> cd();
  hhit_aligned_muon -> Write("hhit_aligned_muon", TObject::kOverwrite);
  hist_mx -> Write("hist_mx", TObject::kOverwrite);
  hist_my -> Write("hist_my", TObject::kOverwrite);
  hist_theta -> Write("hist_theta", TObject::kOverwrite);

}
