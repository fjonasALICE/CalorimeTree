#include "PlottingClass.h"
#include "plotHistosFromTree.h"
#include "TSystem.h"

const char *suffix = "pdf";
TString gDataSetName = "";
TString gMCSetName = "";

// HistosFromTree paths are dataset/trainConfig/cut/HistosFromTree.root, matching
// the dataSet token used in plotHistosFromTree legend headers.
TString datasetNameFromHistosPath(TString path)
{
  TObjArray *parts = path.Tokenize("/");
  int n = parts->GetEntries();
  TString name = "";
  if (n >= 4)
    name = ((TObjString *)parts->At(n - 4))->GetString();
  delete parts;
  return name;
}

const int kNCutSteps = 11;
const char *kCutStepNames[kNCutSteps] = {
    "All", "Accepted", "Emin", "Time", "Ncells", "NLM", "DistBC", "TrackMatching", "Exotic", "M02", "Iso"};
const int kPhotonIDStep = 9;
const int kIsolationStep = 10;
const int kEffColors[kNCutSteps] = {kGray + 2, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1,
                                    kOrange + 7, kCyan + 2, kViolet + 1, kAzure + 2, kPink + 7, kTeal - 7};
const char *kPtGenAxis = "#it{p}_{T}^{gen} (GeV/#it{c})";
const char *kPtRecAxis = "#it{p}_{T}^{rec} (GeV/#it{c})";

TH2F *loadTH2(TFile *f, TString qaDir, TString histName, TString source)
{
  TDirectory *dQA = (TDirectory *)f->Get(qaDir);
  if (!dQA)
    FATAL(Form("Directory '%s' not found in %s", qaDir.Data(), source.Data()))
  TH2F *h2 = (TH2F *)dQA->Get(histName);
  if (!h2)
    FATAL(Form("Histogram '%s' not found in %s:%s", histName.Data(), source.Data(), qaDir.Data()))
  return h2;
}

THnSparse *loadSparse(TFile *f, TString qaDir, TString histName, TString source)
{
  TDirectory *dQA = (TDirectory *)f->Get(qaDir);
  if (!dQA)
    FATAL(Form("Directory '%s' not found in %s", qaDir.Data(), source.Data()))
  THnSparse *h = (THnSparse *)dQA->Get(histName);
  if (!h)
    FATAL(Form("Histogram '%s' not found in %s:%s", histName.Data(), source.Data(), qaDir.Data()))
  return h;
}

void plotDataMC(TH1 *hData, TH1 *hMC, TString xAxisLabel, TString pdfPath, double ptLo, double ptHi, double xLow = 42., double xHigh = 42.)
{
  hData->Scale(1. / hData->Integral());
  hMC->Scale(1. / hMC->Integral());

  Plotting1D P;
  P.New(hData, "Data", 20, 2, kBlack);
  P.New(hMC, "MC", 24, 2, kRed + 1);
  P.SetAxisLabel(xAxisLabel, "Normalized counts");
  P.SetAxisRange(xLow, xHigh);
  P.SetLegend(0.62, 0.88, 0.48, 0.64);
  P.NewLatex(0.9, 0.9, Form("#bf{ALICE work-in-progress};%s;%s;%.0f < #it{p}_{T} < %.0f GeV/#it{c}",
                           gDataSetName.Data(), gMCSetName.Data(), ptLo, ptHi));
  P.Plot(pdfPath);
}

void compareTH2PtProjections(TH2F *h2Data, TH2F *h2MC, TString outputDir, TString filePrefix, TString xAxisLabel, double xLow = 42., double xHigh = 42.)
{
  for (int i = 0; i < nPtBins; i++) {
    double ptLo = ptBins[i];
    double ptHi = ptBins[i + 1];

    int y1Data = h2Data->GetYaxis()->FindBin(ptLo);
    int y2Data = h2Data->GetYaxis()->FindBin(ptHi - 1e-4);
    int y1MC = h2MC->GetYaxis()->FindBin(ptLo);
    int y2MC = h2MC->GetYaxis()->FindBin(ptHi - 1e-4);

    TH1 *hDataProj = h2Data->ProjectionX(Form("h%s_data_%.0f_%.0f", filePrefix.Data(), ptLo, ptHi), y1Data, y2Data, "e");
    TH1 *hMCProj = h2MC->ProjectionX(Form("h%s_mc_%.0f_%.0f", filePrefix.Data(), ptLo, ptHi), y1MC, y2MC, "e");

    if (hDataProj->Integral() <= 0. || hMCProj->Integral() <= 0.) {
      WARN(Form("Skipping %s projection %.0f-%.0f GeV/c because one histogram is empty", filePrefix.Data(), ptLo, ptHi))
      continue;
    }

    plotDataMC(hDataProj, hMCProj, xAxisLabel,
               Form("%s/%s_pt%.0f_%.0f.%s", outputDir.Data(), filePrefix.Data(), ptLo, ptHi, suffix),
               ptLo, ptHi, xLow, xHigh);
  }
}

// Axis 0 is filled with MatchedTrack.dPhi and axis 1 with MatchedTrack.dEta
// (HistogramLibrary.h), independent of the stored axis titles.
void compareDEtaDPhiPtProjections(THnSparse *hData, THnSparse *hMC, TString outputDir)
{
  const int kAxes[2] = {0, 1};
  const char *kPrefixes[2] = {"dPhi", "dEta"};
  const char *kLabels[2] = {"#Delta#phi", "#Delta#eta"};

  for (int iAxis = 0; iAxis < 2; iAxis++) {
    for (int i = 0; i < nPtBins; i++) {
      double ptLo = ptBins[i];
      double ptHi = ptBins[i + 1];

      int z1Data = hData->GetAxis(2)->FindBin(ptLo);
      int z2Data = hData->GetAxis(2)->FindBin(ptHi - 1e-4);
      int z1MC = hMC->GetAxis(2)->FindBin(ptLo);
      int z2MC = hMC->GetAxis(2)->FindBin(ptHi - 1e-4);

      hData->GetAxis(2)->SetRange(z1Data, z2Data);
      hMC->GetAxis(2)->SetRange(z1MC, z2MC);

      TH1 *hDataProj = hData->Projection(kAxes[iAxis]);
      hDataProj->SetName(Form("h%s_data_%.0f_%.0f", kPrefixes[iAxis], ptLo, ptHi));
      TH1 *hMCProj = hMC->Projection(kAxes[iAxis]);
      hMCProj->SetName(Form("h%s_mc_%.0f_%.0f", kPrefixes[iAxis], ptLo, ptHi));

      if (hDataProj->Integral() <= 0. || hMCProj->Integral() <= 0.) {
        WARN(Form("Skipping %s projection %.0f-%.0f GeV/c because one histogram is empty", kPrefixes[iAxis], ptLo, ptHi))
        continue;
      }

      plotDataMC(hDataProj, hMCProj, kLabels[iAxis],
                 Form("%s/%s_pt%.0f_%.0f.%s", outputDir.Data(), kPrefixes[iAxis], ptLo, ptHi, suffix),
                 ptLo, ptHi);
    }
  }

  hData->GetAxis(2)->SetRange(0, 0);
  hMC->GetAxis(2)->SetRange(0, 0);
}

void compareM02Projections(TString dataHistosPath,
                           TString mcHistosPath,
                           TString outputDir,
                           TString qaDir = "ClusterQA",
                           TString m02HistName = "hIsoGammaM02pT")
{
  ENTER

  gDataSetName = datasetNameFromHistosPath(dataHistosPath);
  gMCSetName = datasetNameFromHistosPath(mcHistosPath);
  gSystem->mkdir(outputDir, kTRUE);

  TFile *fData = TFile::Open(dataHistosPath, "READ");
  if (!fData || fData->IsZombie())
    FATAL(Form("Cannot open data file: %s", dataHistosPath.Data()))
  TFile *fMC = TFile::Open(mcHistosPath, "READ");
  if (!fMC || fMC->IsZombie())
    FATAL(Form("Cannot open MC file: %s", mcHistosPath.Data()))

  TH2F *h2Data = loadTH2(fData, qaDir, m02HistName, dataHistosPath);
  TH2F *h2MC = loadTH2(fMC, qaDir, m02HistName, mcHistosPath);
  compareTH2PtProjections(h2Data, h2MC, outputDir, "M02", "#it{M}_{02}");

  fData->Close();
  fMC->Close();
  EXIT
}

void compareIsoGammaQAProjections(TString dataHistosPath,
                                  TString mcHistosPath,
                                  TString outputDir,
                                  TString qaDir = "ClusterQA",
                                  TString m02HistName = "hIsoGammaM02pT")
{
  ENTER

  gDataSetName = datasetNameFromHistosPath(dataHistosPath);
  gMCSetName = datasetNameFromHistosPath(mcHistosPath);
  gSystem->mkdir(outputDir, kTRUE);

  TFile *fData = TFile::Open(dataHistosPath, "READ");
  if (!fData || fData->IsZombie())
    FATAL(Form("Cannot open data file: %s", dataHistosPath.Data()))
  TFile *fMC = TFile::Open(mcHistosPath, "READ");
  if (!fMC || fMC->IsZombie())
    FATAL(Form("Cannot open MC file: %s", mcHistosPath.Data()))

  compareTH2PtProjections(loadTH2(fData, qaDir, m02HistName, dataHistosPath),
                          loadTH2(fMC, qaDir, m02HistName, mcHistosPath),
                          outputDir, "M02", "#it{M}_{02}");
  compareTH2PtProjections(loadTH2(fData, qaDir, "hIsoGammaNCellsPt", dataHistosPath),
                          loadTH2(fMC, qaDir, "hIsoGammaNCellsPt", mcHistosPath),
                          outputDir, "NCells", "#it{N}_{cells}");
  compareTH2PtProjections(loadTH2(fData, qaDir, "hIsoGammaTimePt", dataHistosPath),
                          loadTH2(fMC, qaDir, "hIsoGammaTimePt", mcHistosPath),
                          outputDir, "Time", "#it{t}_{cluster} (ns)", -50., 50.);
  compareDEtaDPhiPtProjections(loadSparse(fData, qaDir, "hIsoGammadEtadPhiPt", dataHistosPath),
                               loadSparse(fMC, qaDir, "hIsoGammadEtadPhiPt", mcHistosPath),
                               outputDir);

  fData->Close();
  fMC->Close();
  EXIT
}

TH1 *requireHist(TDirectory *dir, const char *dirName, const char *histName, TString source)
{
  if (!dir)
    FATAL(Form("Directory '%s' not found in %s. Reproduce HistosFromTree.root before calculating efficiencies.", dirName, source.Data()))
  TH1 *h = (TH1 *)dir->Get(histName);
  if (!h)
    FATAL(Form("Histogram '%s/%s' not found in %s. Reproduce HistosFromTree.root before calculating efficiencies.", dirName, histName, source.Data()))
  return h;
}

TH1 *rebinGenPt(TH1 *hRaw, TString name, const char *xTitle = kPtGenAxis)
{
  TH1 *hRebin = hRaw->Rebin(nPtBins, name.Data(), ptBins);
  if (!hRebin)
    FATAL(Form("Failed to rebin '%s' onto the efficiency pT bins.", hRaw->GetName()))
  hRebin->SetDirectory(nullptr);
  hRebin->GetXaxis()->SetTitle(xTitle);
  return hRebin;
}

TH1 *numeratorAtCut(TH2 *hCutFlow, int step, TString name, const char *xTitle = kPtGenAxis)
{
  TH1D *hProj = hCutFlow->ProjectionY(name + "_fine", step + 1, step + 1, "e");
  hProj->SetDirectory(nullptr);
  TH1 *hNum = rebinGenPt(hProj, name, xTitle);
  delete hProj;
  return hNum;
}

void plotEfficiencyCurves(TH1 **effs, TH2 *hCutFlow, int lastStep, int resultStep, TString denomNote, TString pdfPath,
                          const char *xAxisTitle = kPtGenAxis)
{
  Plotting1D PEff;
  for (int step = 0; step <= lastStep; step++) {
    if (step == resultStep)
      continue;
    PEff.New(effs[step], hCutFlow->GetXaxis()->GetBinLabel(step + 1), 24, 1.5, kEffColors[step]);
  }
  PEff.New(effs[resultStep], hCutFlow->GetXaxis()->GetBinLabel(resultStep + 1), 20, 2, kBlack);
  PEff.SetAxisRange(ptBins[0], ptBins[nPtBins], 0., 1.05);
  PEff.SetAxisLabel(xAxisTitle, "#epsilon");
  PEff.SetLegend(0.15, 0.5, 0.42, 0.9, true, 0.5);
  PEff.NewLatex(0.55, 0.88, denomNote);
  PEff.Plot(pdfPath);
}

void fillEfficiency(TH2 *hCutFlow, TH1 *hDen, const char *family, int lastStep, TH1 **nums, TH1 **effs,
                    const char *xTitle = kPtGenAxis)
{
  for (int step = 0; step <= lastStep; step++) {
    TString numName = Form("hNum_%s_%s", family, kCutStepNames[step]);
    nums[step] = numeratorAtCut(hCutFlow, step, numName, xTitle);
    effs[step] = (TH1 *)nums[step]->Clone(Form("hEff_%s_%s", family, kCutStepNames[step]));
    effs[step]->SetDirectory(nullptr);
    effs[step]->Divide(hDen);
    effs[step]->GetYaxis()->SetTitle("#epsilon");
  }
}

void calculatePhotonEfficiencies(TString mcHistosPath, TString outputDir)
{
  ENTER
  // Photon reconstruction efficiency:
  //   numerator   IsoGammaQA/hTruePhotonMCPtAfterCuts at M02 (photon ID, no isolation)
  //   denominator Gammas/hGammaGenPtPhotonInAcc (pdg 22 in acceptance)
  // Isolated prompt-photon efficiency:
  //   numerator   IsoGammaQA/hPromptIsoGenMCPtAfterCuts at isolation
  //   denominator Gammas/hGammaGenPtSignalInAcc (prompt, generator-isolated, in acceptance)
  // No-conversion variants use the same denominators and the *NoConv numerators,
  // which drop clusters tagged as converted photons.
  // Rec-pT variants use the *MCRecPt numerators (cluster pT) over the same
  // generator-pT denominators, rebinned onto the same edges.
  TFile *fMC = TFile::Open(mcHistosPath, "READ");
  if (!fMC || fMC->IsZombie())
    FATAL(Form("Cannot open MC file: %s", mcHistosPath.Data()))

  TDirectory *dGammas = (TDirectory *)fMC->Get("Gammas");
  TDirectory *dIsoGammaQA = (TDirectory *)fMC->Get("IsoGammaQA");
  TH1 *hDenPhotonsRaw = requireHist(dGammas, "Gammas", "hGammaGenPtPhotonInAcc", mcHistosPath);
  TH1 *hDenSignalRaw = requireHist(dGammas, "Gammas", "hGammaGenPtSignalInAcc", mcHistosPath);
  TH2 *hNumPhotons = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hTruePhotonMCPtAfterCuts", mcHistosPath);
  TH2 *hNumSignal = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hPromptIsoGenMCPtAfterCuts", mcHistosPath);
  TH2 *hNumPhotonsNoConv = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hTruePhotonNoConvMCPtAfterCuts", mcHistosPath);
  TH2 *hNumSignalNoConv = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hPromptIsoGenNoConvMCPtAfterCuts", mcHistosPath);
  TH2 *hNumPhotonsRec = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hTruePhotonMCRecPtAfterCuts", mcHistosPath);
  TH2 *hNumSignalRec = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hPromptIsoGenMCRecPtAfterCuts", mcHistosPath);
  TH2 *hNumPhotonsNoConvRec = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hTruePhotonNoConvMCRecPtAfterCuts", mcHistosPath);
  TH2 *hNumSignalNoConvRec = (TH2 *)requireHist(dIsoGammaQA, "IsoGammaQA", "hPromptIsoGenNoConvMCRecPtAfterCuts", mcHistosPath);

  TString effDir = outputDir + "/Efficiency";
  gSystem->mkdir(effDir, kTRUE);

  TH1 *hDenPhotons = rebinGenPt(hDenPhotonsRaw, "hDen_AllPhotonsInAcc");
  TH1 *hDenSignal = rebinGenPt(hDenSignalRaw, "hDen_PromptIsoGenInAcc");

  TH1 *photonNums[kNCutSteps] = {nullptr};
  TH1 *photonEffs[kNCutSteps] = {nullptr};
  TH1 *signalNums[kNCutSteps] = {nullptr};
  TH1 *signalEffs[kNCutSteps] = {nullptr};
  fillEfficiency(hNumPhotons, hDenPhotons, "PhotonReco", kPhotonIDStep, photonNums, photonEffs);
  fillEfficiency(hNumSignal, hDenSignal, "PromptIso", kIsolationStep, signalNums, signalEffs);

  TH1 *photonNoConvNums[kNCutSteps] = {nullptr};
  TH1 *photonNoConvEffs[kNCutSteps] = {nullptr};
  TH1 *signalNoConvNums[kNCutSteps] = {nullptr};
  TH1 *signalNoConvEffs[kNCutSteps] = {nullptr};
  fillEfficiency(hNumPhotonsNoConv, hDenPhotons, "PhotonRecoNoConv", kPhotonIDStep, photonNoConvNums, photonNoConvEffs);
  fillEfficiency(hNumSignalNoConv, hDenSignal, "PromptIsoNoConv", kIsolationStep, signalNoConvNums, signalNoConvEffs);

  TH1 *photonRecNums[kNCutSteps] = {nullptr};
  TH1 *photonRecEffs[kNCutSteps] = {nullptr};
  TH1 *signalRecNums[kNCutSteps] = {nullptr};
  TH1 *signalRecEffs[kNCutSteps] = {nullptr};
  TH1 *photonNoConvRecNums[kNCutSteps] = {nullptr};
  TH1 *photonNoConvRecEffs[kNCutSteps] = {nullptr};
  TH1 *signalNoConvRecNums[kNCutSteps] = {nullptr};
  TH1 *signalNoConvRecEffs[kNCutSteps] = {nullptr};
  fillEfficiency(hNumPhotonsRec, hDenPhotons, "PhotonRecoRecPt", kPhotonIDStep, photonRecNums, photonRecEffs, kPtRecAxis);
  fillEfficiency(hNumSignalRec, hDenSignal, "PromptIsoRecPt", kIsolationStep, signalRecNums, signalRecEffs, kPtRecAxis);
  fillEfficiency(hNumPhotonsNoConvRec, hDenPhotons, "PhotonRecoNoConvRecPt", kPhotonIDStep, photonNoConvRecNums, photonNoConvRecEffs, kPtRecAxis);
  fillEfficiency(hNumSignalNoConvRec, hDenSignal, "PromptIsoNoConvRecPt", kIsolationStep, signalNoConvRecNums, signalNoConvRecEffs, kPtRecAxis);

  TH1 *hPhotonRecoEff = (TH1 *)photonEffs[kPhotonIDStep]->Clone("hPhotonRecoEff");
  hPhotonRecoEff->SetDirectory(nullptr);
  TH1 *hIsolatedPromptPhotonRecoEff = (TH1 *)signalEffs[kIsolationStep]->Clone("hIsolatedPromptPhotonRecoEff");
  hIsolatedPromptPhotonRecoEff->SetDirectory(nullptr);
  TH1 *hPhotonRecoEffNoConv = (TH1 *)photonNoConvEffs[kPhotonIDStep]->Clone("hPhotonRecoEffNoConv");
  hPhotonRecoEffNoConv->SetDirectory(nullptr);
  TH1 *hIsolatedPromptPhotonRecoEffNoConv = (TH1 *)signalNoConvEffs[kIsolationStep]->Clone("hIsolatedPromptPhotonRecoEffNoConv");
  hIsolatedPromptPhotonRecoEffNoConv->SetDirectory(nullptr);
  TH1 *hPhotonRecoEffRecPt = (TH1 *)photonRecEffs[kPhotonIDStep]->Clone("hPhotonRecoEffRecPt");
  hPhotonRecoEffRecPt->SetDirectory(nullptr);
  TH1 *hIsolatedPromptPhotonRecoEffRecPt = (TH1 *)signalRecEffs[kIsolationStep]->Clone("hIsolatedPromptPhotonRecoEffRecPt");
  hIsolatedPromptPhotonRecoEffRecPt->SetDirectory(nullptr);
  TH1 *hPhotonRecoEffNoConvRecPt = (TH1 *)photonNoConvRecEffs[kPhotonIDStep]->Clone("hPhotonRecoEffNoConvRecPt");
  hPhotonRecoEffNoConvRecPt->SetDirectory(nullptr);
  TH1 *hIsolatedPromptPhotonRecoEffNoConvRecPt = (TH1 *)signalNoConvRecEffs[kIsolationStep]->Clone("hIsolatedPromptPhotonRecoEffNoConvRecPt");
  hIsolatedPromptPhotonRecoEffNoConvRecPt->SetDirectory(nullptr);

  plotEfficiencyCurves(photonEffs, hNumPhotons, kPhotonIDStep, kPhotonIDStep,
                       "Denominator: generator photons in acceptance",
                       Form("%s/PhotonReconstructionEfficiency.%s", effDir.Data(), suffix));
  plotEfficiencyCurves(signalEffs, hNumSignal, kIsolationStep, kIsolationStep,
                       "Denominator: prompt, generator-isolated photons in acceptance",
                       Form("%s/IsolatedPromptPhotonEfficiency.%s", effDir.Data(), suffix));
  plotEfficiencyCurves(photonNoConvEffs, hNumPhotonsNoConv, kPhotonIDStep, kPhotonIDStep,
                       "No conversions; denominator: generator photons in acceptance",
                       Form("%s/PhotonReconstructionEfficiencyNoConv.%s", effDir.Data(), suffix));
  plotEfficiencyCurves(signalNoConvEffs, hNumSignalNoConv, kIsolationStep, kIsolationStep,
                       "No conversions; denominator: prompt, generator-isolated photons in acceptance",
                       Form("%s/IsolatedPromptPhotonEfficiencyNoConv.%s", effDir.Data(), suffix));
  plotEfficiencyCurves(photonRecEffs, hNumPhotonsRec, kPhotonIDStep, kPhotonIDStep,
                       "Reconstructed #it{p}_{T}; denominator: generator photons in acceptance",
                       Form("%s/PhotonReconstructionEfficiencyRecPt.%s", effDir.Data(), suffix), kPtRecAxis);
  plotEfficiencyCurves(signalRecEffs, hNumSignalRec, kIsolationStep, kIsolationStep,
                       "Reconstructed #it{p}_{T}; denominator: prompt, generator-isolated photons in acceptance",
                       Form("%s/IsolatedPromptPhotonEfficiencyRecPt.%s", effDir.Data(), suffix), kPtRecAxis);
  plotEfficiencyCurves(photonNoConvRecEffs, hNumPhotonsNoConvRec, kPhotonIDStep, kPhotonIDStep,
                       "No conversions, reconstructed #it{p}_{T}; denominator: generator photons in acceptance",
                       Form("%s/PhotonReconstructionEfficiencyNoConvRecPt.%s", effDir.Data(), suffix), kPtRecAxis);
  plotEfficiencyCurves(signalNoConvRecEffs, hNumSignalNoConvRec, kIsolationStep, kIsolationStep,
                       "No conversions, reconstructed #it{p}_{T}; denominator: prompt, generator-isolated photons in acceptance",
                       Form("%s/IsolatedPromptPhotonEfficiencyNoConvRecPt.%s", effDir.Data(), suffix), kPtRecAxis);

  TFile fOut(Form("%s/PhotonEfficiency.root", effDir.Data()), "RECREATE");
  hDenPhotons->Write();
  hDenSignal->Write();
  for (int step = 0; step <= kPhotonIDStep; step++) {
    photonNums[step]->Write();
    photonEffs[step]->Write();
  }
  for (int step = 0; step <= kIsolationStep; step++) {
    signalNums[step]->Write();
    signalEffs[step]->Write();
  }
  for (int step = 0; step <= kPhotonIDStep; step++) {
    photonNoConvNums[step]->Write();
    photonNoConvEffs[step]->Write();
  }
  for (int step = 0; step <= kIsolationStep; step++) {
    signalNoConvNums[step]->Write();
    signalNoConvEffs[step]->Write();
  }
  hPhotonRecoEff->Write();
  hIsolatedPromptPhotonRecoEff->Write();
  for (int step = 0; step <= kPhotonIDStep; step++) {
    photonRecNums[step]->Write();
    photonRecEffs[step]->Write();
    photonNoConvRecNums[step]->Write();
    photonNoConvRecEffs[step]->Write();
  }
  for (int step = 0; step <= kIsolationStep; step++) {
    signalRecNums[step]->Write();
    signalRecEffs[step]->Write();
    signalNoConvRecNums[step]->Write();
    signalNoConvRecEffs[step]->Write();
  }
  hPhotonRecoEffNoConv->Write();
  hIsolatedPromptPhotonRecoEffNoConv->Write();
  hPhotonRecoEffRecPt->Write();
  hIsolatedPromptPhotonRecoEffRecPt->Write();
  hPhotonRecoEffNoConvRecPt->Write();
  hIsolatedPromptPhotonRecoEffNoConvRecPt->Write();
  fOut.Close();

  fMC->Close();
  EXIT
}

void correctResults(TString dataHistosPath,
                    TString mcHistosPath,
                    TString outputDir = "correctResults/default",
                    TString qaDir = "ClusterQA",
                    TString m02HistName = "hIsoGammaM02pT")
{
  ENTER
  gSystem->mkdir(outputDir, kTRUE);
  compareIsoGammaQAProjections(dataHistosPath, mcHistosPath, outputDir + "/QA", qaDir, m02HistName);
  calculatePhotonEfficiencies(mcHistosPath, outputDir);
  EXIT
}
