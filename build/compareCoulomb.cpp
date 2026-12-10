// Executar a partir de build/. Compilacao e explicacao: COULOMB_README.md.
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include "TCanvas.h"
#include "TDatime.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1.h"
#include "TLegend.h"
#include "TNamed.h"
#include "TROOT.h"
#include "TString.h"
#include "../external/CoulCorrLevyIntegral/CoulCorrCalc.h"
#undef HBARC // Cada .cpp do calculador continua usando a constante original.
#include "../include/data_func.h"
#include "../include/AnalysisLog.h"

int main(int argc, char **argv)
{
    // CONFIGURACAO: valores do exemplo DOS AUTORES, nao de um fit dos seus dados.
    double alpha = 1.2;
    double R = 5.3;       // fm, fonte esferica no PCMS (repouso do par).
    double lambda = 0.8;
    const double qMin = 0.001, qMax = 0.300, dq = 0.001; // qinv = 2k*, GeV/c.
    const double norm = 1.0, epsilon = 0.0; // Mesma baseline para as duas curvas.

    // Opcional: histogramas Sig SS / Mix SS e Sig OS / Mix OS em qinv [GeV/c].
    // Use histogramas normalizados e SEM correcao Coulomb previa. Nao usar SS/OS.
    // Deixe vazio para comparar apenas os modelos. Nao forneca qLCMS aqui.
    const char *dataFile[2] = {"", ""};
    const char *histName[2] = {"", ""};

    // Tambem aceita: ./compareCoulomb alpha R lambda
    auto &log = AnalysisLog::instance();
    try {
        if (argc != 1 && argc != 4)
            throw std::runtime_error("Uso: ./compareCoulomb [alpha R_fm lambda]");
        if (argc == 4) {
            alpha = std::stod(argv[1]);
            R = std::stod(argv[2]);
            lambda = std::stod(argv[3]);
        }
        if (!std::isfinite(alpha) || !std::isfinite(R) || !std::isfinite(lambda) ||
            alpha < 0.8 || alpha > 2.0 || R < 2.0 || R > 12.0 || lambda < 0.0)
            throw std::runtime_error("Comparacao com parametrizacao SS: 0.8<=alpha<=2, 2<=R<=12 fm, lambda>=0.");
        if (lambda > 1.0)
            std::cout << "[NOTE] lambda>1: parametro efetivo de fit, nao fracao core-halo fisica.\n";

        gROOT->SetBatch(kTRUE);
        TDatime date;
        std::string dir = std::filesystem::absolute(Form(
            "data/coulomb_comparison/run_%d_%06d", date.GetDate(), date.GetTime())).string();
        if (!std::filesystem::create_directories(dir))
            throw std::runtime_error("Diretorio ja existe: " + dir + "; aguarde um segundo.");
        TString settings = Form("alpha=%.10g R_fm=%.10g lambda=%.10g norm=%.10g epsilon=%.10g qinv=[%.3g,%.3g] dq=%.3g betaT=0; inputs=%s",
            alpha, R, lambda, norm, epsilon, qMin, qMax, dq,
            argc == 1 ? "exemplo dos autores" : "argumentos do usuario");
        std::cout << "[STEP-START] " << settings << "\n[MKDIR] " << dir << '\n';
        log.addSavedObject(LogEntryType::Generic, settings.Data(), dir, "");

        // SS preserva a formula original. OS muda eta, remove A2 e C0 vira 1.
        CoulCorrCalc ss;
        CoulCorrCalc os(true);
        ss.SetIntegrationProperties(10, 1e-9);
        os.SetIntegrationProperties(10, 1e-9);

        const int n = std::lround((qMax - qMin) / dq) + 1;
        TGraph gSS(n), gOld(n), gOS(n), gKSS(n), gKOld(n), gKOS(n), gDelta(n), gLegacy(n);
        TGraph *graphs[] = {&gSS, &gOld, &gOS, &gKSS, &gKOld, &gKOS, &gDelta, &gLegacy};
        const char *names[] = {"C_SS_integral", "C_SS_param", "C_OS_integral",
            "K_SS_integral", "K_SS_param", "K_OS_integral", "relative_K_SS", "C_SS_legacy_call"};
        for (int j = 0; j < 8; ++j) {
            graphs[j]->SetName(names[j]);
            graphs[j]->SetLineWidth(2);
        }
        std::ofstream table(dir + "/curves.csv");
        if (!table) throw std::runtime_error("Falha ao abrir curves.csv");
        table << std::setprecision(12) << "qinv_GeV,K_SS_integral,K_SS_param,K_OS_integral,C_SS_integral,C_SS_param,C_OS_integral,relative_K_SS,C_SS_legacy_call\n";
        double maxDelta = 0;
        for (int i = 0; i < n; ++i) {
            double q = qMin + i * dq;
            double x[1] = {q};
            double parCoul[2] = {alpha, R}; // Ordem exigida por KCoulomb!
            double parLegacy[5] = {lambda, R, alpha, epsilon, norm};
            double pureSS = ss.PureCorrFuncValueLambda(alpha, R, 1.0, q);
            double coreSS = ss.FullCorrFuncValue(alpha, R, q);
            double coreOS = os.FullCorrFuncValue(alpha, R, q); // Ja e K_OS.
            double kSS = coreSS / pureSS;
            double kOld = KCoulomb(x, parCoul);
            double baseline = norm * (1.0 + epsilon * q);
            double cSS = baseline * (1.0 - lambda + lambda * coreSS);
            double cOld = baseline * (1.0 - lambda + lambda * pureSS * kOld);
            double cOS = baseline * (1.0 - lambda + lambda * coreOS);
            // Diagnostico da chamada atual de FitLevyDR: lambda entra como alpha.
            double cLegacy = baseline * (1.0 - lambda + lambda * pureSS * KCoulomb(x, parLegacy));
            double delta = (kOld / kSS - 1.0);
            if (!std::isfinite(cSS) || !std::isfinite(cOS) || !std::isfinite(cOld) ||
                !std::isfinite(delta) || kSS <= 0 || coreOS <= 0)
                throw std::runtime_error(Form("Resultado invalido em q=%.6g", q));
            gSS.SetPoint(i, q, cSS); gOld.SetPoint(i, q, cOld); gOS.SetPoint(i, q, cOS);
            gKSS.SetPoint(i, q, kSS); gKOld.SetPoint(i, q, kOld); gKOS.SetPoint(i, q, coreOS);
            gDelta.SetPoint(i, q, delta); gLegacy.SetPoint(i, q, cLegacy);
            table << q << ',' << kSS << ',' << kOld << ',' << coreOS << ',' << cSS << ','
                  << cOld << ',' << cOS << ',' << delta << ',' << cLegacy << '\n';
            if (q >= 0.02) maxDelta = std::max(maxDelta, std::abs(delta));
        }
        table.close();
        if (!table) throw std::runtime_error("Falha ao gravar curves.csv");
        std::cout << "[CHECK] max |K_param/K_integral - 1|, q>=0.02 GeV: " << maxDelta << '\n';
        log.addSavedObject(LogEntryType::Generic, Form("n=%d; max_relative_K_q_ge_0.02=%.10g; integration=10,1e-9", n, maxDelta), dir, "curves.csv");

        // Leitura opcional de dados: apenas sobreposicao, sem ajustar parametros.
        TH1 *data[2] = {nullptr, nullptr};
        for (int j = 0; j < 2; ++j) {
            if (std::string(dataFile[j]).empty()) continue;
            std::string path = std::filesystem::absolute(dataFile[j]).string();
            std::cout << "[READ] " << path << " object=" << histName[j] << '\n';
            TFile input(path.c_str(), "READ");
            if (input.IsZombie()) throw std::runtime_error("Falha ao abrir " + path);
            auto *h = dynamic_cast<TH1 *>(input.Get(histName[j]));
            if (!h || h->GetDimension() != 1) throw std::runtime_error("Histograma 1D ausente: " + std::string(histName[j]));
            data[j] = static_cast<TH1 *>(h->Clone(j == 0 ? "data_SS" : "data_OS"));
            data[j]->SetDirectory(nullptr);
            data[j]->SetStats(false);
            data[j]->SetMarkerStyle(20);
            log.addInputFile(path);
            log.addSavedObject(LogEntryType::Generic, Form("object=%s bins=%d", histName[j], h->GetNbinsX()), path, "");
        }

        TCanvas canvas("coulomb", "SS e OS com parametros fixos", 1200, 900);
        canvas.Divide(2, 2);
        gSS.SetLineColor(kBlue + 1); gOld.SetLineColor(kRed + 1); gOld.SetLineStyle(2);
        gOS.SetLineColor(kGreen + 2);
        gKSS.SetLineColor(kBlue + 1); gKOld.SetLineColor(kRed + 1); gKOld.SetLineStyle(2);
        gKOS.SetLineColor(kGreen + 2);
        canvas.cd(1);
        gSS.SetTitle("SS: HBT + Coulomb; q_{inv} [GeV/c]; C_{SS}");
        gSS.Draw("AL"); gOld.Draw("L SAME");
        if (data[0]) data[0]->Draw("E SAME");
        TLegend legSS(0.40, 0.68, 0.88, 0.88);
        legSS.SetBorderSize(0);
        legSS.AddEntry(&gSS, "Integral dos autores", "l");
        legSS.AddEntry(&gOld, "Parametrizacao SS: {alpha, R}", "l");
        legSS.Draw();
        canvas.cd(2);
        gOS.SetTitle("OS: Coulomb, mesmos R, #alpha, #lambda; q_{inv} [GeV/c]; C_{OS}");
        gOS.Draw("AL");
        if (data[1]) data[1]->Draw("E SAME");
        canvas.cd(3);
        gKOS.SetTitle("Correcao do core (#lambda=1); q_{inv} [GeV/c]; K_{C}");
        gKOS.SetMinimum(0.0);
        gKOS.Draw("AL"); gKSS.Draw("L SAME"); gKOld.Draw("L SAME");
        TLegend legK(0.45, 0.65, 0.88, 0.88);
        legK.SetBorderSize(0);
        legK.AddEntry(&gKSS, "SS integral", "l"); legK.AddEntry(&gKOld, "SS parametrizacao", "l");
        legK.AddEntry(&gKOS, "OS integral", "l"); legK.Draw();
        canvas.cd(4);
        gDelta.SetTitle("Comparacao numerica SS; q_{inv} [GeV/c]; K_{param}/K_{integral} - 1");
        gDelta.Draw("AL");
        canvas.SaveAs((dir + "/comparison.pdf").c_str());
        canvas.SaveAs((dir + "/comparison.png").c_str());
        TFile output((dir + "/curves.root").c_str(), "CREATE");
        if (output.IsZombie()) throw std::runtime_error("Falha ao criar curves.root");
        for (auto *g : graphs) g->Write();
        for (auto *h : data) if (h) h->Write();
        TNamed metadata("settings", settings.Data()); metadata.Write();
        canvas.Write();
        output.Close();
        if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("Falha ao gravar curves.root");
        for (const char *name : {"curves.csv", "curves.root", "comparison.pdf", "comparison.png"}) {
            if (!std::filesystem::exists(dir + "/" + name)) throw std::runtime_error("Saida ausente: " + std::string(name));
            std::cout << "[WRITE] " << dir << '/' << name << " mode=new\n";
            log.addSavedObject(LogEntryType::Generic, "mode=new; 8 graphs + metadata/canvas; optional data", dir, name);
        }
        log.save(dir, "compareCoulomb");
        std::cout << "[STEP-END] success; log em " << dir << '\n';
    } catch (const std::exception &e) {
        std::cerr << "[ERROR] " << e.what() << " action=abort\n";
        log.addSavedObject(LogEntryType::Generic, e.what(), "", "");
        log.save("logs", "compareCoulomb_failed");
        return 1;
    }
    return 0;
}
