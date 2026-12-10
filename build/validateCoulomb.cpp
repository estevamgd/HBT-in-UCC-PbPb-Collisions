// Testes numericos separados para nao complicar compareCoulomb.cpp.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include "../external/CoulCorrLevyIntegral/CoulCorrCalc.h"

int main()
{
    CoulCorrCalc ss, os(true), ssFine, osFine(true), ssOriginal;
    ssOriginal.SetIntegrationProperties(8, 1e-7);
    ss.SetIntegrationProperties(10, 1e-9);
    os.SetIntegrationProperties(10, 1e-9);
    ssFine.SetIntegrationProperties(12, 1e-10);
    osFine.SetIntegrationProperties(12, 1e-10);
    std::ifstream reference("../external/CoulCorrLevyIntegral/original_ss_reference.txt");
    if (!reference) { std::cerr << "Execute a partir de build/\n"; return 1; }
    std::cout << "[READ] ../external/CoulCorrLevyIntegral/original_ss_reference.txt\n";
    double alpha, R, q, original, maxSS = 0, maxConvergence = 0;
    int rows = 0, failures = 0;
    while (reference >> alpha >> R >> q >> original) {
        ++rows;
        double value = ss.FullCorrFuncValue(alpha, R, q);
        double osValue = os.FullCorrFuncValue(alpha, R, q);
        double ssError = std::abs(ssOriginal.FullCorrFuncValue(alpha,R,q) / original - 1.0);
        double convSS = std::abs(value / ssFine.FullCorrFuncValue(alpha, R, q) - 1.0);
        double convOS = std::abs(osValue / osFine.FullCorrFuncValue(alpha, R, q) - 1.0);
        maxSS = std::max(maxSS, ssError);
        maxConvergence = std::max({maxConvergence, convSS, convOS});
        if (!std::isfinite(value) || !std::isfinite(osValue) ||
            !std::isfinite(convSS) || !std::isfinite(convOS) ||
            ssError > 1e-12 || convSS > 2e-5 || convOS > 2e-5 || osValue < 1.0)
            { ++failures; std::cerr << "grid " << alpha << " " << R << " " << q << " " << ssError << " " << convSS << " " << convOS << " os=" << osValue << "\n"; }
        if (os.PureCorrFuncValueLambda(alpha, R, 0.8, q) != 1.0 ||
            os.FullCorrFuncValueLambda(alpha, R, 0.0, q) != 1.0 ||
            ss.FullCorrFuncValueLambda(alpha, R, 0.0, q) != 1.0 ||
            std::abs(os.CoulCorrValue(alpha, R, q) - osValue) > 1e-12)
            ++failures;
    }
    if (rows != 36) ++failures;
    // Limite R=0: SS = 2*Gamow(+eta), OS = Gamow(-eta).
    // Testa sinal, normalizacao e ausencia do termo de Bose-Einstein em OS.
    for (double Q : {0.001, 0.02, 0.1, 0.3}) {
        double eta = FINESTRUCTURE_CONSTANT * Mass_Pi / Q;
        double gSS = 2*M_PI*eta / std::expm1(2*M_PI*eta);
        double gOS = -2*M_PI*eta / std::expm1(-2*M_PI*eta);
        if (std::abs(ss.FullCorrFuncValue(1.2, 0., Q)/(2*gSS)-1) > 1e-12 ||
            std::abs(os.FullCorrFuncValue(1.2, 0., Q)/gOS-1) > 1e-12) ++failures;
    }
    // Interacao muito fraca: recupera C0_SS e C0_OS=1, sem usar eta=0 singular.
    ss.SetParticleMass(1e-4);
    os.SetParticleMass(1e-4);
    for (double Q : {0.02, 0.1, 0.3}) {
        double freeSS = 1 + std::exp(-std::pow(Q*5.3/HBARC, 1.2));
        if (std::abs(ss.FullCorrFuncValue(1.2, 5.3, Q)-freeSS) > 1e-3 ||
            std::abs(os.FullCorrFuncValue(1.2, 5.3, Q)-1) > 1e-3) { ++failures; std::cerr << "weak " << Q << " ss=" << ss.FullCorrFuncValue(1.2,5.3,Q) << " free=" << freeSS << " os=" << os.FullCorrFuncValue(1.2,5.3,Q) << "\n"; }
    }
    std::cout << "[CHECK] SS original: " << rows << " pontos; max erro relativo=" << maxSS
              << "\n[CHECK] Integracao 10/1e-9 vs 12/1e-10: max relativo=" << maxConvergence
              << "\n[CHECK] Limite pontual, interacao fraca, lambda=0, C0_OS=1"
              << "\n[RESULT] failures=" << failures << '\n';
    return failures ? 1 : 0;
}
