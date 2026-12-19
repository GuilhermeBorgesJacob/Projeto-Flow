#define _USE_MATH_DEFINES
#include <vector>
#include <array>
#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <algorithm>
#include <omp.h>

enum PointType { SOLID = 0, FLUID = 1, WALL = 2 };

// ============================================================
// 1. MALHA: retangulo regular com um bloco solido (o degrau)
//    i = linha (y, i=0 e o chao), j = coluna (x)
// ============================================================
class Grid {
    public:
        int nx, ny;          // colunas e linhas
        int iStep, jStep;    // indices do degrau (y = h e x = 0)
        double dx, dy;
        std::vector<double> x, y;
        std::vector<std::vector<int>> type;

        void constructor(int nx0, int ny0, double dx0, double dy0,
                         double xMin, int jStep0, int iStep0) {
            nx = nx0; ny = ny0; dx = dx0; dy = dy0;
            jStep = jStep0; iStep = iStep0;
            x.resize(nx);
            y.resize(ny);
            for (int j = 0; j < nx; j++) x[j] = xMin + j*dx;
            for (int i = 0; i < ny; i++) y[i] = i*dy;
            type.assign(ny, std::vector<int>(nx, FLUID));
            for (int i = 0; i < ny; i++) {
                for (int j = 0; j < nx; j++) {
                    if (i < iStep && j < jStep) type[i][j] = SOLID;
                    else if ((j == jStep && i < iStep) || (i == iStep && j < jStep)) type[i][j] = WALL;
                }
            }
        }
};

// ============================================================
// 2. CAMPO ESCALAR: malha regular => derivadas sao so (F[+1]-F)/dx
// ============================================================
class scalarField {
    public:
        int lines, columns;
        double dx, dy;
        std::vector<std::vector<double>> F;

        void constructor(int lin, int col, double dx0, double dy0) {
            lines = lin; columns = col; dx = dx0; dy = dy0;
            F.assign(lin, std::vector<double>(col, 0.0));
        }
        double Ddx_forward(int i, int j)  { return (F[i][j+1] - F[i][j])/dx; }
        double Ddx_rearward(int i, int j) { return (F[i][j] - F[i][j-1])/dx; }
        double Ddy_forward(int i, int j)  { return (F[i+1][j] - F[i][j])/dy; }
        double Ddy_rearward(int i, int j) { return (F[i][j] - F[i-1][j])/dy; }
};

// ============================================================
// 3. ESCOAMENTO: variaveis primitivas, U (eq. 6), fluxos f e g
// ============================================================
class flowSim {
    public:
        Grid grid;
        scalarField rho, u, v, p, e, T;
        std::array<scalarField,4> U, f, g;
        double Cp, Cv, R, gam;

        void constructor(double Cp0, double Cv0, Grid grid0) {
            Cp = Cp0; Cv = Cv0; R = Cp - Cv; gam = Cp/Cv;
            grid = grid0;
            int lin = grid.ny, col = grid.nx;
            rho.constructor(lin, col, grid.dx, grid.dy);
            u.constructor(lin, col, grid.dx, grid.dy);
            v.constructor(lin, col, grid.dx, grid.dy);
            p.constructor(lin, col, grid.dx, grid.dy);
            e.constructor(lin, col, grid.dx, grid.dy);
            T.constructor(lin, col, grid.dx, grid.dy);
            for (int k = 0; k < 4; k++) {
                U[k].constructor(lin, col, grid.dx, grid.dy);
                f[k].constructor(lin, col, grid.dx, grid.dy);
                g[k].constructor(lin, col, grid.dx, grid.dy);
            }
        }
        void calculateU() {
            #pragma omp parallel for
            for (int i = 0; i < grid.ny; i++) {
                for (int j = 0; j < grid.nx; j++) {
                    U[0].F[i][j] = rho.F[i][j];
                    U[1].F[i][j] = rho.F[i][j]*u.F[i][j];
                    U[2].F[i][j] = rho.F[i][j]*v.F[i][j];
                    U[3].F[i][j] = rho.F[i][j]*(e.F[i][j] + 0.5*(u.F[i][j]*u.F[i][j] + v.F[i][j]*v.F[i][j]));
                }
            }
        }
        void calculateFluxes() {
            #pragma omp parallel for
            for (int i = 0; i < grid.ny; i++) {
                for (int j = 0; j < grid.nx; j++) {
                    double r = rho.F[i][j], uu = u.F[i][j], vv = v.F[i][j], pp = p.F[i][j];
                    double rhoE = U[3].F[i][j];
                    f[0].F[i][j] = r*uu;
                    f[1].F[i][j] = r*uu*uu + pp;
                    f[2].F[i][j] = r*uu*vv;
                    f[3].F[i][j] = (rhoE + pp)*uu;      // rho*u*H = (rho*E + p)*u
                    g[0].F[i][j] = r*vv;
                    g[1].F[i][j] = r*uu*vv;
                    g[2].F[i][j] = r*vv*vv + pp;
                    g[3].F[i][j] = (rhoE + pp)*vv;
                }
            }
        }
        void decodeU() {
            #pragma omp parallel for
            for (int i = 0; i < grid.ny; i++) {
                for (int j = 0; j < grid.nx; j++) {
                    rho.F[i][j] = U[0].F[i][j];
                    u.F[i][j] = U[1].F[i][j]/U[0].F[i][j];
                    v.F[i][j] = U[2].F[i][j]/U[0].F[i][j];
                    e.F[i][j] = U[3].F[i][j]/U[0].F[i][j] - 0.5*(u.F[i][j]*u.F[i][j] + v.F[i][j]*v.F[i][j]);
                    T.F[i][j] = e.F[i][j]/Cv;
                    p.F[i][j] = rho.F[i][j]*R*T.F[i][j];
                }
            }
        }
};

// ============================================================
// 4. CONDICOES DE CONTORNO (Tabela 2 do fichamento)
// ============================================================
class boundaryConditionsClass {
    public:
        double rho_infinity, u_infinity, v_infinity, p_infinity;

        boundaryConditionsClass(double rho, double u, double v, double p) {
            rho_infinity = rho; u_infinity = u; v_infinity = v; p_infinity = p;
        }
        void setFreestream(flowSim &flow, int i, int j) {
            flow.rho.F[i][j] = rho_infinity;
            flow.u.F[i][j] = u_infinity;
            flow.v.F[i][j] = v_infinity;
            flow.p.F[i][j] = p_infinity;
        }
        void copyPoint(flowSim &flow, int i, int j, int is, int js) {
            // extrapolacao de ordem zero: (i,j) recebe o valor de (is,js)
            flow.rho.F[i][j] = flow.rho.F[is][js];
            flow.u.F[i][j] = flow.u.F[is][js];
            flow.v.F[i][j] = flow.v.F[is][js];
            flow.p.F[i][j] = flow.p.F[is][js];
        }
        void updateThermo(flowSim &flow) {
            for (int i = 0; i < flow.grid.ny; i++) {
                for (int j = 0; j < flow.grid.nx; j++) {
                    flow.e.F[i][j] = flow.p.F[i][j]/((flow.gam - 1.0)*flow.rho.F[i][j]);
                    flow.T.F[i][j] = flow.p.F[i][j]/(flow.rho.F[i][j]*flow.R);
                }
            }
        }
        void initialize(flowSim &flow) {
            for (int i = 0; i < flow.grid.ny; i++)
                for (int j = 0; j < flow.grid.nx; j++)
                    setFreestream(flow, i, j);
            updateThermo(flow);
            flow.calculateU();
            flow.calculateFluxes();
        }
        void apply(flowSim &flow) {
            int nx = flow.grid.nx, ny = flow.grid.ny;
            int iS = flow.grid.iStep, jS = flow.grid.jStep;

            // saida supersonica: 0 condicoes fisicas, tudo extrapolado
            for (int i = 0; i < ny; i++) copyPoint(flow, i, nx-1, i, nx-2);

            // chao depois do degrau: so vn = 0 (v = 0)
            for (int j = jS; j < nx; j++) {
                copyPoint(flow, 0, j, 1, j);
                flow.v.F[0][j] = 0.0;
            }
            // teto do duto: v = 0
            for (int j = 0; j < nx; j++) {
                copyPoint(flow, ny-1, j, ny-2, j);
                flow.v.F[ny-1][j] = 0.0;
            }
            // face vertical do degrau (x = 0): u = 0
            for (int i = 0; i < iS; i++) {
                copyPoint(flow, i, jS, i, jS+1);
                flow.u.F[i][jS] = 0.0;
            }
            // topo do degrau (y = h, x < 0): v = 0
            for (int j = 0; j < jS; j++) {
                copyPoint(flow, iS, j, iS+1, j);
                flow.v.F[iS][j] = 0.0;
            }
            // quina entre a face vertical e o chao
            flow.u.F[0][jS] = 0.0;
            flow.v.F[0][jS] = 0.0;

            // entrada supersonica: 4 condicoes fisicas, tudo fixo
            for (int i = iS; i < ny; i++) setFreestream(flow, i, 0);

            updateThermo(flow);
        }
};

// ============================================================
// Declaracoes
// ============================================================
double stepSize(flowSim &flow, double CFL);
void macCormack(flowSim &flow, flowSim &predictedFlow, flowSim &correctedFlow,
                boundaryConditionsClass &boundaryConditions, double dt, double Cdiss);
void artificialDissipation(flowSim &flow, flowSim &correctedFlow, double Cdiss);
double maxChange(flowSim &a, flowSim &b);
bool deuNan(flowSim &flow);
void writeVTKfile(flowSim &flow, std::string fileName);

// ============================================================
// 6. MAIN
// ============================================================
int main() {
    std::string outputFileName = "escoamento.vtk";
    std::string outputFileName2 = "escoamentoFinal.vtk";

    // gas e escoamento livre
    double Cp = 1004.0, Cv = 717.0;
    double R = Cp - Cv, gam = Cp/Cv;
    double Minf = 2.0, Tinf = 288.16, pinf = 1.01325e5;
    double rho_infinity = pinf/(R*Tinf);
    double u_infinity = Minf*std::sqrt(gam*R*Tinf);
    double v_infinity = 0.0;

    // geometria (h = altura do degrau) e numericos
    double h = 0.01;
    int ppH = 20;
    int nx = 30*ppH + 1, ny = 6*ppH + 1;
    double CFL = 0.5;
    double Cdiss = 0.2;
    int MAXiterations = 20000;
    double tol = 1.0e-6;

    Grid grid;
    grid.constructor(nx, ny, h/ppH, h/ppH, -5.0*h, 5*ppH, ppH);

    flowSim initialFlow, predictedFlow, correctedFlow;
    correctedFlow.constructor(Cp, Cv, grid);

    boundaryConditionsClass boundCond(rho_infinity, u_infinity, v_infinity, pinf);
    boundCond.initialize(correctedFlow);
    initialFlow = correctedFlow;
    predictedFlow = correctedFlow;

    for (int iteration = 1; iteration <= MAXiterations; iteration++) {
        double dt = stepSize(initialFlow, CFL);
        macCormack(initialFlow, predictedFlow, correctedFlow, boundCond, dt, Cdiss);
        std::swap(initialFlow, correctedFlow);   // agora initialFlow guarda o passo novo

        if (deuNan(initialFlow)) {
            std::cout << "Deu nan na iteracao " << iteration << '\n';
            writeVTKfile(initialFlow, outputFileName);
            break;
        }
        if (iteration % 500 == 0) {
            double res = maxChange(initialFlow, correctedFlow)/rho_infinity;
            std::cout << "iter " << iteration << "  dt=" << dt << "  res=" << res << '\n';
            writeVTKfile(initialFlow, outputFileName);
            if (res < tol) { std::cout << "convergiu\n"; break; }
        }
    }
    writeVTKfile(initialFlow, outputFileName2);
    return 0;
}

// ============================================================
// 5. PASSO DE TEMPO, MACCORMACK E DISSIPACAO
// ============================================================
double stepSize(flowSim &flow, double CFL) {
    // autovalores u, u+c, u-c (secao 3): dt limitado por (|u|+c)/dx + (|v|+c)/dy
    double dtMin = 1.0e30;
    double dx = flow.grid.dx, dy = flow.grid.dy;
    for (int i = 0; i < flow.grid.ny; i++) {
        for (int j = 0; j < flow.grid.nx; j++) {
            if (flow.grid.type[i][j] == SOLID) continue;
            double c = std::sqrt(flow.gam*flow.p.F[i][j]/flow.rho.F[i][j]);
            double dt = 1.0/((std::fabs(flow.u.F[i][j]) + c)/dx + (std::fabs(flow.v.F[i][j]) + c)/dy);
            dtMin = std::min(dtMin, dt);
        }
    }
    return CFL*dtMin;
}

void macCormack(flowSim &flow, flowSim &predictedFlow, flowSim &correctedFlow,
                boundaryConditionsClass &boundaryConditions, double dt, double Cdiss) {
    int nx = flow.grid.nx, ny = flow.grid.ny;

    flow.calculateU();
    flow.calculateFluxes();

    // preditor: diferencas adiantadas
    #pragma omp parallel for
    for (int i = 1; i < ny-1; i++) {
        for (int j = 1; j < nx-1; j++) {
            if (flow.grid.type[i][j] != FLUID) continue;
            for (int k = 0; k < 4; k++) {
                predictedFlow.U[k].F[i][j] = flow.U[k].F[i][j]
                    - dt*(flow.f[k].Ddx_forward(i,j) + flow.g[k].Ddy_forward(i,j));
            }
        }
    }
    predictedFlow.decodeU();
    boundaryConditions.apply(predictedFlow);
    predictedFlow.calculateU();
    predictedFlow.calculateFluxes();

    // corretor: diferencas atrasadas
    #pragma omp parallel for
    for (int i = 1; i < ny-1; i++) {
        for (int j = 1; j < nx-1; j++) {
            if (flow.grid.type[i][j] != FLUID) continue;
            for (int k = 0; k < 4; k++) {
                correctedFlow.U[k].F[i][j] = 0.5*(predictedFlow.U[k].F[i][j] + flow.U[k].F[i][j]
                    - dt*(predictedFlow.f[k].Ddx_rearward(i,j) + predictedFlow.g[k].Ddy_rearward(i,j)));
            }
        }
    }
    artificialDissipation(flow, correctedFlow, Cdiss);

    correctedFlow.decodeU();
    boundaryConditions.apply(correctedFlow);
}

void artificialDissipation(flowSim &flow, flowSim &correctedFlow, double Cdiss) {
    // usa o estado no tempo n (flow), que tem U e p validos em todos os pontos
    int nx = flow.grid.nx, ny = flow.grid.ny;
    #pragma omp parallel for
    for (int i = 1; i < ny-1; i++) {
        for (int j = 1; j < nx-1; j++) {
            if (flow.grid.type[i][j] != FLUID) continue;
            double pc = flow.p.F[i][j];
            double sx = Cdiss*std::fabs(flow.p.F[i][j+1] - 2.0*pc + flow.p.F[i][j-1])
                             /(flow.p.F[i][j+1] + 2.0*pc + flow.p.F[i][j-1]);
            double sy = Cdiss*std::fabs(flow.p.F[i+1][j] - 2.0*pc + flow.p.F[i-1][j])
                             /(flow.p.F[i+1][j] + 2.0*pc + flow.p.F[i-1][j]);
            for (int k = 0; k < 4; k++) {
                correctedFlow.U[k].F[i][j] +=
                    sx*(flow.U[k].F[i][j+1] - 2.0*flow.U[k].F[i][j] + flow.U[k].F[i][j-1])
                  + sy*(flow.U[k].F[i+1][j] - 2.0*flow.U[k].F[i][j] + flow.U[k].F[i-1][j]);
            }
        }
    }
}

// ============================================================
// UTILIDADES: residuo, deteccao de nan, saida VTK
// ============================================================
double maxChange(flowSim &a, flowSim &b) {
    double m = 0.0;
    for (int i = 0; i < a.grid.ny; i++)
        for (int j = 0; j < a.grid.nx; j++)
            if (a.grid.type[i][j] != SOLID)
                m = std::max(m, std::fabs(a.rho.F[i][j] - b.rho.F[i][j]));
    return m;
}

bool deuNan(flowSim &flow) {
    for (int i = 0; i < flow.grid.ny; i++) {
        for (int j = 0; j < flow.grid.nx; j++) {
            if (flow.grid.type[i][j] == SOLID) continue;
            if (std::isnan(flow.rho.F[i][j])) { std::cout << "Nan: rho i,j=" << i << "," << j << '\n'; return true; }
            if (std::isnan(flow.u.F[i][j]))   { std::cout << "Nan: u i,j="   << i << "," << j << '\n'; return true; }
            if (std::isnan(flow.v.F[i][j]))   { std::cout << "Nan: v i,j="   << i << "," << j << '\n'; return true; }
            if (std::isnan(flow.p.F[i][j]))   { std::cout << "Nan: p i,j="   << i << "," << j << '\n'; return true; }
        }
    }
    return false;
}

void writeVTKfile(flowSim &flow, std::string fileName) {
    std::ofstream out(fileName, std::fstream::out | std::fstream::trunc);
    if (!out.is_open()) return;
    int nx = flow.grid.nx, ny = flow.grid.ny;
    out << "# vtk DataFile Version 3.0\nDegrau supersonico\nASCII\nDATASET STRUCTURED_GRID\n\n";
    out << "DIMENSIONS " << nx << " " << ny << " 1\n";
    out << "POINTS " << nx*ny << " float\n";
    for (int i = 0; i < ny; i++)
        for (int j = 0; j < nx; j++)
            out << flow.grid.x[j] << " " << flow.grid.y[i] << " 0.0\n";

    out << "\nPOINT_DATA " << nx*ny << "\n";
    auto writeScalar = [&](const char *name, scalarField &s) {
        out << "SCALARS " << name << " float 1\nLOOKUP_TABLE default\n";
        for (int i = 0; i < ny; i++)
            for (int j = 0; j < nx; j++)
                out << (flow.grid.type[i][j] == SOLID ? 0.0f : static_cast<float>(s.F[i][j])) << "\n";
    };
    writeScalar("Pressure", flow.p);
    writeScalar("Density", flow.rho);
    writeScalar("Temperature", flow.T);

    scalarField M;
    M.constructor(ny, nx, flow.grid.dx, flow.grid.dy);
    for (int i = 0; i < ny; i++) {
        for (int j = 0; j < nx; j++) {
            double c = std::sqrt(flow.gam*flow.p.F[i][j]/flow.rho.F[i][j]);
            M.F[i][j] = std::sqrt(flow.u.F[i][j]*flow.u.F[i][j] + flow.v.F[i][j]*flow.v.F[i][j])/c;
        }
    }
    writeScalar("Mach", M);

    out << "\nVECTORS Velocity float\n";
    for (int i = 0; i < ny; i++) {
        for (int j = 0; j < nx; j++) {
            bool s = (flow.grid.type[i][j] == SOLID);
            out << (s ? 0.0f : static_cast<float>(flow.u.F[i][j])) << " "
                << (s ? 0.0f : static_cast<float>(flow.v.F[i][j])) << " 0.0\n";
        }
    }
    out.close();
}
