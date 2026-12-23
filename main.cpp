#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <algorithm>
using namespace std;

const int MAX = 50;
const int SCEN = 2000;
int n;
double ead[MAX], pd[MAX], lgd[MAX], corr[MAX][MAX], L[MAX][MAX];
double losses[SCEN], cap;
bool hasCorr, hasCap;
double el, var95, hhi, capRatio;
const char* conc;

void oshibka(const char* s) {
    cout << "\nОшибка: " << s << "\n";
    exit(1);
}

double chislo(double a, double b) {
    double x;
    if (!(cin >> x) || !isfinite(x)) oshibka("введено не число");
    if (x < a || x > b) oshibka("число вне допустимого диапазона");
    return x;
}

double nextRand(unsigned long long& state) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return ((state >> 11) + 0.5) / 9007199254740992.0;
}

bool cholesky() {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) L[i][j] = 0;
        for (int j = 0; j <= i; j++) {
            double s = corr[i][j];
            for (int k = 0; k < j; k++) s -= L[i][k] * L[j][k];
            if (i == j) {
                if (s < -1e-9) return false;
                L[i][j] = (s > 0) ? sqrt(s) : 0.0;
            } else {
                L[i][j] = (L[j][j] > 1e-12) ? (s / L[j][j]) : 0.0;
            }
        }
    }
    return true;
}

void raschet() {
    double totalEad = 0;
    el = 0;
    hhi = 0;
    for (int i = 0; i < n; i++) {
        el += ead[i] * pd[i] * lgd[i];
        totalEad += ead[i];
    }
    for (int i = 0; i < n; i++) {
        double share = ead[i] / totalEad;
        hhi += share * share;
    }
    conc = (hhi < 0.25) ? "низкая" : (hhi < 0.50 ? "средняя" : "высокая");

    unsigned long long seed = 42;
    for (int s = 0; s < SCEN; s++) {
        losses[s] = 0;
        double z[MAX];
        for (int i = 0; i < n; i++) {
            double u1 = nextRand(seed), u2 = nextRand(seed);
            z[i] = sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
            double y = 0;
            for (int j = 0; j <= i; j++) y += L[i][j] * z[j];
            double phi = 0.5 * erfc(-y / 1.4142135623730951);
            if (phi < pd[i]) losses[s] += ead[i] * lgd[i];
        }
    }
    sort(losses, losses + SCEN, greater<double>());
    var95 = losses[(int)(0.05 * SCEN)];

    double c = hasCap ? cap : 0.10 * totalEad;
    double req = (var95 > 0.08 * totalEad) ? var95 : (0.08 * totalEad);
    capRatio = (c / req) * 100.0;
}

int main() {
    system("chcp 65001 > nul");

    cout << "Количество кредитов (1 - 50): ";
    double t = chislo(1, 50);
    if (t != (int)t) oshibka("количество кредитов должно быть целым");
    n = (int)t;

    cout << "Суммы кредитов EAD (0.01 - 1e12): ";
    for (int i = 0; i < n; i++) ead[i] = chislo(0.01, 1e12);

    cout << "Вероятности дефолта PD (0 - 1): ";
    for (int i = 0; i < n; i++) pd[i] = chislo(0, 1);

    cout << "Доля потерь при дефолте LGD (0 - 1): ";
    for (int i = 0; i < n; i++) lgd[i] = chislo(0, 1);

    cout << "Ввести матрицу корреляций? (1 - да, 0 - нет): ";
    double f1 = chislo(0, 1);
    if (f1 != (int)f1) oshibka("нужно ввести 0 или 1");
    hasCorr = ((int)f1 == 1);
    if (hasCorr) {
        cout << "Матрица корреляций " << n << "x" << n << " (от -1 до 1):\n";
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) corr[i][j] = chislo(-1, 1);
        for (int i = 0; i < n; i++) {
            if (fabs(corr[i][i] - 1.0) > 1e-6) oshibka("на диагонали матрицы корреляций должны быть 1");
            for (int j = 0; j < i; j++)
                if (fabs(corr[i][j] - corr[j][i]) > 1e-6) oshibka("матрица корреляций должна быть симметричной");
        }
    } else {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) corr[i][j] = (i == j) ? 1.0 : 0.0;
    }
    if (!cholesky()) oshibka("матрица корреляций не является положительно полуопределённой");

    cout << "Указать капитал банка? (1 - да, 0 - по умолчанию 10% от портфеля): ";
    double f2 = chislo(0, 1);
    if (f2 != (int)f2) oshibka("нужно ввести 0 или 1");
    hasCap = ((int)f2 == 1);
    if (hasCap) {
        cout << "Капитал банка (> 0): ";
        cap = chislo(1e-6, 1e15);
    }

    raschet();

    cout << fixed << setprecision(0);
    cout << "\nОжидаемые потери (EL): " << el << "\n";
    cout << "VAR (95%): " << var95 << "\n";
    cout << setprecision(4) << "Индекс концентрации HHI: " << hhi << " (" << conc << ")\n";
    cout << setprecision(1) << "Достаточность капитала: " << capRatio << "%\n";
    cout << "Оценка капитала: " << (capRatio >= 100.0 ? "достаточен" : "недостаточен") << "\n";
    return 0;
}
