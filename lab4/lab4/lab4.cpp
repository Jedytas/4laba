#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>


using namespace std;

struct Result {
    vector<double> Time;
    vector<double> X;
};

vector<double> F(double a0, double a1, double b0, const vector<double>& y, double u) {
    double dx = y[1];
    double dv = -a1 * y[1] - a0 * y[0] + b0 * u;
    return { dx, dv };
}

Result Simulate(double a0, double a1, double b0, double k, double tau, double dt, double tStop) {
    int n = static_cast<int>(ceil(tStop / dt)) + 1;
    vector<double> t(n), x(n), v(n), u(n);
    for (int i = 0; i < n; i++) t[i] = i * dt;
    x[0] = 0.0;
    v[0] = 0.0;

    for (int i = 0; i < n - 1; i++) {
        double ti = t[i];
        double tDel = ti - tau;
        double xDel = 0.0;

        if (tDel > 0.0) {
            int j = static_cast<int>(floor(tDel / dt));
            if (j >= n - 1) xDel = x[n - 1];
            else {
                double tJ = j * dt;
                double alpha = (tDel - tJ) / dt;
                if (alpha <= 0) xDel = x[j];
                else if (alpha >= 1) xDel = x[j + 1];
                else xDel = (1.0 - alpha) * x[j] + alpha * x[j + 1];
            }
        }

        double g = ti >= 0.0 ? 1.0 : 0.0;
        u[i] = k * (g - xDel);

        vector<double> y = { x[i], v[i] };
        auto k1 = F(a0, a1, b0, y, u[i]);
        auto k2 = F(a0, a1, b0, { y[0] + 0.5 * dt * k1[0], y[1] + 0.5 * dt * k1[1] }, u[i]);
        auto k3 = F(a0, a1, b0, { y[0] + 0.5 * dt * k2[0], y[1] + 0.5 * dt * k2[1] }, u[i]);
        auto k4 = F(a0, a1, b0, { y[0] + dt * k3[0], y[1] + dt * k3[1] }, u[i]);

        double xNext = y[0] + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
        double vNext = y[1] + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
        x[i + 1] = xNext;
        v[i + 1] = vNext;
    }

    return { t, x };
}

string FormatDouble(double v) {
    ostringstream ss;
    ss << fixed << setprecision(2) << v;
    string s = ss.str();
    for (char& c : s) if (c == '.') c = '_';
    return s;
}

int main() {
    setlocale(LC_ALL, "rus");
    double a0 = 2.0;
    double a1 = 0.5;
    double b0 = 1.0;
    double dt = 0.01;
    double tStop = 20.0;

    vector<double> kValues = { 1.0, 3.0, 6.0 };
    vector<double> tauValues = { 0.0, 0.5, 1.0, 2.0 };



    for (double k : kValues) {
        cout << "k = " << k << "\n";

        int n = static_cast<int>(ceil(tStop / dt)) + 1;
        vector<double> timeValues(n);
        for (int i = 0; i < n; i++) timeValues[i] = i * dt;

        vector<vector<double>> resultsX;

        for (double tau : tauValues) {
            auto simulation = Simulate(a0, a1, b0, k, tau, dt, tStop);
            resultsX.push_back(simulation.X);
            cout << "  тау = " << tau << "\n";
        }

        ostringstream fileNameStream;
        fileNameStream << "k" << FormatDouble(k) << ".csv";
        ofstream out(fileNameStream.str());
        out << setprecision(10);

        out << "t";
        for (double tau : tauValues)
            out << ",x_tau" << FormatDouble(tau);
        out << "\n";

        for (int i = 0; i < n; i++) {
            out << timeValues[i];
            for (size_t j = 0; j < tauValues.size(); j++)
                out << "," << resultsX[j][i];
            out << "\n";
        }

        cout << "Сохранено в файл  " << fileNameStream.str() << "\n";
    }

    return 0;
}
