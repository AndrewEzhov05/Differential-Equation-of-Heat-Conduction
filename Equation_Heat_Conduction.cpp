#include <iostream>
#include <cmath>
#include <iomanip>
using namespace std;
 
#define pi 3.1415926535897932
#define l 10.0
#define T 1.0
#define a 1.0
#define k 4
 
double f(double x, double t) {
    return 0;
}
 
double phi(double x) {
    double sum = 0;
    for (int j = 0; j < k; j++) {
        sum += j * sin((pi * j * x) / l);
    }
    return sum;
}
 
double uExact(double x, double t) {
    double sum = 0;
    for (int j = 0; j < k; j++) {
        sum += j * exp(-pow(((j * pi) / l), 2) * t) * sin((pi * j * x) / l);
    }
    return sum;
}
 
double** createArray(int n, int m) {
    double** u = new double* [n + 1];
    for (int count = 0; count < n + 1; count++)
        u[count] = new double[m + 1];
    return u;
}
 
void deleteArray(double** u, int n) {
    for (int count = 0; count <= n; count++) {
        delete[] u[count];
    }
    delete[] u;
}
 
double** doDifferenceScheme(double** u, double h, double tau) {
    int n = l / h;
    int m = T / tau;
    for (int i = 1; i < n; i++) {
        u[i][0] = phi(i * h);
    }
 
    for (int j = 0; j <= m; j++) {
        u[0][j] = 0;
        u[n][j] = 0;
    }
 
    for (int j = 0; j < m; j++) {
        for (int i = 1; i < n; i++) {
            u[i][j + 1] = u[i][j] + tau * (pow(a / h, 2) * (u[i + 1][j] - 2 * u[i][j] + u[i - 1][j]) + f(i * h, j * tau));
        }
    }
    return u;
}
 
double doRungeRule(double** u, double** uLast, int n, int m) {
    double norm = 0;
    for (int i = 1; i < n; i++) {
        for (int j = 1; j <= m; j++) {
            if (fabs(u[i * 2][j * 4] - uLast[i][j]) > norm)
                norm = fabs(u[i * 2][j * 4] - uLast[i][j]);
        }
    }
    return norm;
}
 
int main() {
    cout << setprecision(16) << fixed;
    const double eps = 0.0001;
    double h = 1;
    double tau = 0.1;
    int n = l / h;
    int m = T / tau;
 
    double norm = eps + 1;
    double** uLast = createArray(n, m);
    double** u = 0;
 
    uLast = doDifferenceScheme(uLast, h, tau);
    h /= 2;
    tau /= 4;
 
    cout << "The maximum error of the Runge Rule:\n";
    while (norm > eps) {
        n = l / h;
        m = T / tau;
        u = createArray(n, m);
        u = doDifferenceScheme(u, h, tau);
        norm = doRungeRule(u, uLast, n / 2, m / 4);
        deleteArray(uLast, n / 2);
        uLast = u;
        h /= 2;
        tau /= 4;
        cout << norm << '\n';
    }
 
    double inaccuracy = 0;
    for (int i = 1; i < n; i++) {
        for (int j = 1; j <= m; j++) {
            if (fabs(u[i][j] - uExact(i * h * 2, j * tau * 4)) > inaccuracy)
                inaccuracy = fabs(u[i * 2][j * 4] - uExact(i * h * 2, j * tau * 4));
        }
    }
 
    cout << "The maximum error with an exact solution:\n" << inaccuracy;
 
    /*
    cout << setprecision(5) << fixed;
    for (int j = 0; j <= k; j++) {
        cout << '\n' << '\n' << j << '\n';
        for (int i = 0; i <= n; i++) {
            cout << u[i][j] << ' ';
        }
    }*/
 
    deleteArray(u, n);
 
    return 0;
}