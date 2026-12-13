#include "Aerodynamics.hpp"

void Aerodynamics::linear()
{
    analysis = Analysis::linear;
    for (auto &wing:wings)
    {
        wing->analysis = Analysis::linear;
        if (wing->mu.westBC == BC::None && wing->mu.eastBC == BC::None
            && wing->chi[3]->curveType == CurveType::Boundary && wing->chi[1]->curveType == CurveType::Boundary)
            wing->phi1.reset(new ChebyshevU(wing->nx, wing->mx));
        else if (wing->mu.westBC == BC::None && wing->chi[3]->curveType == CurveType::Boundary)
            wing->phi1.reset(new JacobiBeta(wing->nx, wing->mx));
        else if (wing->mu.eastBC == BC::None && wing->chi[1]->curveType == CurveType::Boundary)
            wing->phi1.reset(new JacobiAlpha(wing->nx, wing->mx));
        else
            wing->phi1.reset(new ChebyshevT(wing->nx, wing->mx));
        if (wing->mu.southBC == BC::None && wing->mu.northBC == BC::None
            && wing->chi[0]->curveType == CurveType::Boundary && wing->chi[2]->curveType == CurveType::Boundary)
            wing->phi2.reset(new ChebyshevU(wing->ny, wing->my));
        else if (wing->mu.southBC == BC::None && wing->chi[0]->curveType == CurveType::Boundary)
            wing->phi2.reset(new JacobiBeta(wing->ny, wing->my));
        else if (wing->mu.northBC == BC::None && wing->chi[2]->curveType == CurveType::Boundary)
            wing->phi2.reset(new JacobiAlpha(wing->ny, wing->my));
        else
            wing->phi2.reset(new ChebyshevT(wing->ny, wing->my));
        wing->init();
    }
    // Influence of the wing surfaces on each other
    bw.set_size(wings.size(), wings.size());
    for (size_t sD = 0; sD < wings.size(); sD++)
    {
        arma::vec  x1_gl = wings[sD]->phi1->xg;
        arma::vec  w1_gl = wings[sD]->phi1->wg;
        arma::vec dx1_gl = wings[sD]->phi1->dxg;
        arma::vec dw1_gl = wings[sD]->phi1->dwg;
        arma::vec  x2_gl = wings[sD]->phi2->xg;
        arma::vec  w2_gl = wings[sD]->phi2->wg;
        arma::vec dx2_gl = wings[sD]->phi2->dxg;
        arma::vec dw2_gl = wings[sD]->phi2->dwg;
        auto [x_0_gl, y_0_gl] = Lagrange::TransfiniteQuadMap( x1_gl,  x2_gl, wings[sD]->chi);
        auto [x_1_gl, y_1_gl] = Lagrange::TransfiniteQuadMap(dx1_gl,  x2_gl, wings[sD]->chi);
        auto [x_2_gl, y_2_gl] = Lagrange::TransfiniteQuadMap( x1_gl, dx2_gl, wings[sD]->chi);
        auto [dx_0_gldx1, dx_0_gldx2, dy_0_gldx1, dy_0_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl,  x2_gl, wings[sD]->chi);
        auto [dx_1_gldx1, dx_1_gldx2, dy_1_gldx1, dy_1_gldx2] = Lagrange::TransfiniteQuadMetrics(dx1_gl,  x2_gl, wings[sD]->chi);
        auto [dx_2_gldx1, dx_2_gldx2, dy_2_gldx1, dy_2_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl, dx2_gl, wings[sD]->chi);
        arma::vec cw1 = wings[sD]->phi1->weightFunctionDerivativeFactor(dx1_gl);
        arma::vec cw2 = wings[sD]->phi2->weightFunctionDerivativeFactor(dx2_gl);
        arma::mat  T1  (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        arma::mat  T1_1(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        arma::mat dT1  (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        T1.col(0)   = wings[sD]->phi1->constant(wings[sD]->nx);
        T1_1.col(0) = wings[sD]->phi1->constant(wings[sD]->nx);
        dT1.col(0)  = wings[sD]->phi1->constantDerivative(wings[sD]->nx);
        T1.col(1)   = wings[sD]->phi1->linear(x1_gl);
        T1_1.col(1) = wings[sD]->phi1->linear(dx1_gl);
        dT1.col(1)  = wings[sD]->phi1->linearDerivative(wings[sD]->nx);
        for (size_t p = 1; p < wings[sD]->nx-1; p++)
        {
            wings[sD]->phi1->next(p,  x1_gl, T1);
            wings[sD]->phi1->next(p, dx1_gl, T1_1);
            wings[sD]->phi1->nextDerivative(p, x1_gl, T1, dT1);
        }
        arma::mat  T2  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
        arma::mat  T2_2(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
        arma::mat dT2  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
        T2.col(0)   = wings[sD]->phi2->constant(wings[sD]->ny);
        T2_2.col(0) = wings[sD]->phi2->constant(wings[sD]->ny);
        dT2.col(0)  = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
        T2.col(1)   = wings[sD]->phi2->linear(x2_gl);
        T2_2.col(1) = wings[sD]->phi2->linear(dx2_gl);
        dT2.col(1)  = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
        for (size_t q = 1; q < wings[sD]->ny-1; q++)
        {
            wings[sD]->phi2->next(q,  x2_gl, T2);
            wings[sD]->phi2->next(q, dx2_gl, T2_2);
            wings[sD]->phi2->nextDerivative(q, x2_gl, T2, dT2);
        }
        for (size_t tD = 0; tD < wings.size(); tD++)
            if (sD != tD)
            {
                arma::mat xC = wings[tD]->xC;
                arma::mat yC = wings[tD]->yC;
                bw(tD, sD).zeros(wings[tD]->nxy, wings[sD]->nxy);
                size_t i_min = 0, i_max = wings[tD]->nx, j_min = 0, j_max = wings[tD]->ny;
                if (wings[tD]->phi1->basis == Basis::T || wings[tD]->phi1->basis == Basis::PA)
                    i_min = 1;
                if (wings[tD]->phi1->basis == Basis::T || wings[tD]->phi1->basis == Basis::PB)
                    i_max = wings[tD]->nx-1;
                if (wings[tD]->phi2->basis == Basis::T || wings[tD]->phi2->basis == Basis::PA)
                    j_min = 1;
                if (wings[tD]->phi2->basis == Basis::T || wings[tD]->phi2->basis == Basis::PB)
                    j_max = wings[tD]->ny-1;
                for (size_t jj = 0; jj < wings[sD]->ny; jj++) // Loop over Legendre nodes 2-direction of source
                    for (size_t ii = 0; ii < wings[sD]->nx; ii++) // Loop over Legendre nodes 1-direction of source
                        for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction of target
                            for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction of target
                            {
                                size_t k = i+j*wings[tD]->nx;
                                arma::vec::fixed<2> r_0 = {x_0_gl(ii, jj) - xC(i, j), y_0_gl(ii, jj) - yC(i, j)};
                                arma::vec::fixed<2> r_1 = {x_1_gl(ii, jj) - xC(i, j), y_1_gl(ii, jj) - yC(i, j)};
                                arma::vec::fixed<2> r_2 = {x_2_gl(ii, jj) - xC(i, j), y_2_gl(ii, jj) - yC(i, j)};
                                double r3_0 = pow(norm(r_0), 3);
                                double r3_1 = pow(norm(r_1), 3);
                                double r3_2 = pow(norm(r_2), 3);
                                double c1_0 =  w1_gl(ii) *  w2_gl(jj)/r3_0 * (r_0(0)*dy_0_gldx2(ii, jj) - r_0(1)*dx_0_gldx2(ii, jj));
                                double c2_0 =  w1_gl(ii) *  w2_gl(jj)/r3_0 * (r_0(0)*dy_0_gldx1(ii, jj) - r_0(1)*dx_0_gldx1(ii, jj));
                                double c1_1 = dw1_gl(ii) *  w2_gl(jj)/r3_1 * (r_1(0)*dy_1_gldx2(ii, jj) - r_1(1)*dx_1_gldx2(ii, jj));
                                double c2_2 =  w1_gl(ii) * dw2_gl(jj)/r3_2 * (r_2(0)*dy_2_gldx1(ii, jj) - r_2(1)*dx_2_gldx1(ii, jj));
                                for (size_t q = 0; q < wings[sD]->ny; q++) // Loop over Polynomial 2-direction of source
                                    for (size_t p = 0; p < wings[sD]->nx; p++) // Loop over  Polynomial 1-direction of source
                                    {
                                        double dmu0dx1 = dT1(ii, p) *  T2(jj, q);
                                        double dmu0dx2 =  T1(ii, p) * dT2(jj, q);
                                        double dmu1dx1 = T1_1(ii, p) *   T2(jj, q) * cw1(ii);
                                        double dmu2dx2 =   T1(ii, p) * T2_2(jj, q) * cw2(jj);

                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= c1_0*dmu0dx1 - c2_0*dmu0dx2 + c1_1*dmu1dx1 - c2_2*dmu2dx2;
                                    }
                            }
                if (sym == Symmetry::y)
                {
                    y_0_gl     =-y_0_gl;
                    y_1_gl     =-y_1_gl;
                    y_2_gl     =-y_2_gl;
                    dy_0_gldx1 =-dy_0_gldx1;
                    dy_1_gldx1 =-dy_1_gldx1;
                    dy_2_gldx1 =-dy_2_gldx1;
                    dy_0_gldx2 =-dy_0_gldx2;
                    dy_1_gldx2 =-dy_1_gldx2;
                    dy_2_gldx2 =-dy_2_gldx2;
                    for (size_t jj = 0; jj < wings[sD]->ny; jj++) // Loop over Legendre nodes 2-direction of source
                        for (size_t ii = 0; ii < wings[sD]->nx; ii++) // Loop over Legendre nodes 1-direction of source
                            for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction of target
                                for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction of target
                                {
                                    size_t k = i+j*wings[tD]->nx;
                                    arma::vec::fixed<2> r_0 = {x_0_gl(ii, jj) - xC(i, j), y_0_gl(ii, jj) - yC(i, j)};
                                    arma::vec::fixed<2> r_1 = {x_1_gl(ii, jj) - xC(i, j), y_1_gl(ii, jj) - yC(i, j)};
                                    arma::vec::fixed<2> r_2 = {x_2_gl(ii, jj) - xC(i, j), y_2_gl(ii, jj) - yC(i, j)};
                                    double r3_0 = pow(norm(r_0), 3);
                                    double r3_1 = pow(norm(r_1), 3);
                                    double r3_2 = pow(norm(r_2), 3);
                                    double c1_0 =  w1_gl(ii) *  w2_gl(jj)/r3_0 * (r_0(0)*dy_0_gldx2(ii, jj) - r_0(1)*dx_0_gldx2(ii, jj));
                                    double c2_0 =  w1_gl(ii) *  w2_gl(jj)/r3_0 * (r_0(0)*dy_0_gldx1(ii, jj) - r_0(1)*dx_0_gldx1(ii, jj));
                                    double c1_1 = dw1_gl(ii) *  w2_gl(jj)/r3_1 * (r_1(0)*dy_1_gldx2(ii, jj) - r_1(1)*dx_1_gldx2(ii, jj));
                                    double c2_2 =  w1_gl(ii) * dw2_gl(jj)/r3_2 * (r_2(0)*dy_2_gldx1(ii, jj) - r_2(1)*dx_2_gldx1(ii, jj));
                                    for (size_t q = 0; q < wings[sD]->ny; q++) // Loop over  Polynomial 2-direction of source
                                        for (size_t p = 0; p < wings[sD]->nx; p++) // Loop over Polynomial 1-direction of source
                                        {
                                            double dmu0dx1 = dT1(ii, p) *  T2(jj, q);
                                            double dmu0dx2 =  T1(ii, p) * dT2(jj, q);
                                            double dmu1dx1 = T1_1(ii, p) *   T2(jj, q) * cw1(ii);
                                            double dmu2dx2 =   T1(ii, p) * T2_2(jj, q) * cw2(jj);

                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += c1_0*dmu0dx1 - c2_0*dmu0dx2 + c1_1*dmu1dx1 - c2_2*dmu2dx2;
                                        }
                                }
                    y_0_gl     =-y_0_gl;
                    y_1_gl     =-y_1_gl;
                    y_2_gl     =-y_2_gl;
                    dy_0_gldx1 =-dy_0_gldx1;
                    dy_1_gldx1 =-dy_1_gldx1;
                    dy_2_gldx1 =-dy_2_gldx1;
                    dy_0_gldx2 =-dy_0_gldx2;
                    dy_1_gldx2 =-dy_1_gldx2;
                    dy_2_gldx2 =-dy_2_gldx2;
                }
                for (const Wake* w:wings[sD]->wakes)
                    for (size_t c = 0; c < 4; c++)
                        if (wings[sD]->chi[c] == w->chi)
                        {
                            arma::vec x1_gl_w(wings[sD]->nx, arma::fill::none), x2_gl_w(wings[sD]->ny, arma::fill::none);
                            arma::vec w1_gl_w(wings[sD]->nx, arma::fill::none), w2_gl_w(wings[sD]->ny, arma::fill::none);
                            arma::vec dx1_gl_w, dw1_gl_w, dx2_gl_w, dw2_gl_w;
                            if (c == 1 || c == 3)
                            {
                                for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                {
                                    fastgl::QuadPair gl_x_w = fastgl::GLPair(wings[sD]->nx, ii+1);
                                    x1_gl_w(ii) =-gl_x_w.x();
                                    w1_gl_w(ii) = gl_x_w.weight;
                                }
                                x2_gl_w  = wings[sD]->phi2->xg;
                                w2_gl_w  = wings[sD]->phi2->wg;
                                dx2_gl_w = wings[sD]->phi2->dxg;
                                dw2_gl_w = wings[sD]->phi2->dwg;
                            }
                            else
                            {
                                x1_gl_w  = wings[sD]->phi1->xg;
                                w1_gl_w  = wings[sD]->phi1->wg;
                                dx1_gl_w = wings[sD]->phi1->dxg;
                                dw1_gl_w = wings[sD]->phi1->dwg;
                                for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                {
                                    fastgl::QuadPair gl_y_w = fastgl::GLPair(wings[sD]->ny, jj+1);
                                    x2_gl_w(jj) =-gl_y_w.x();
                                    w2_gl_w(jj) = gl_y_w.weight;
                                }
                            }
                            arma::vec x1_gauss = Chebyshev::gaussLobatto(wings[sD]->nx);
                            arma::vec x2_gauss = Chebyshev::gaussLobatto(wings[sD]->ny);
                            arma::mat T1_gauss = Lagrange::interpolationMatrix(x1_gauss, x1_gl_w);
                            arma::mat T2_gauss = Lagrange::interpolationMatrix(x2_gauss, x2_gl_w);
                            if (c == 0) // South
                            {
                                arma::mat dT1_gauss = Lagrange::interpolationMatrix(x1_gauss, dx1_gl_w);
                                arma::vec xw_0 =  T1_gauss * wings[sD]->x.col(0);
                                arma::vec yw_0 =  T1_gauss * wings[sD]->y.col(0);
                                arma::vec xw_1 = dT1_gauss * wings[sD]->x.col(0);
                                arma::vec yw_1 = dT1_gauss * wings[sD]->y.col(0);
                                arma::mat T1_w  (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                arma::mat T1_1_w(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                arma::mat dT1_w (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                T1_w.col(0)   = wings[sD]->phi1->constant(wings[sD]->nx);
                                T1_1_w.col(0) = wings[sD]->phi1->constant(wings[sD]->nx);
                                dT1_w.col(0)  = wings[sD]->phi1->constantDerivative(wings[sD]->nx);
                                T1_w.col(1)   = wings[sD]->phi1->linear(x1_gl_w);
                                T1_1_w.col(1) = wings[sD]->phi1->linear(dx1_gl_w);
                                dT1_w.col(1)  = wings[sD]->phi1->linearDerivative(wings[sD]->nx);
                                for (size_t p = 1; p < wings[sD]->nx-1; p++)
                                {
                                    wings[sD]->phi1->next(p,  x1_gl_w, T1_w);
                                    wings[sD]->phi1->next(p, dx1_gl_w, T1_1_w);
                                    wings[sD]->phi1->nextDerivative(p, x1_gl_w, T1_w, dT1_w);
                                }
                                arma::vec cw1_w = wings[sD]->phi1->weightFunctionDerivativeFactor(dx1_gl_w);
                                double w2_w = wings[sD]->phi2->weightFunction(-1);
                                for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                        {
                                            double t2_w = wings[sD]->phi2->left(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                    arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x2_gl_w(jj), 2);
                                                    double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 + x2_gl_w(jj), 2);
                                                    for (size_t p = 0; p < wings[sD]->nx; p++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1_w(ii)) * psi2_w; 
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw_0 *=-1;
                                    yw_1 *=-1;
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        {
                                            double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                            double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                            for (size_t q = 0; q < wings[sD]->ny; q++)
                                            {
                                                double t2_w = wings[sD]->phi2->left(q);
                                                double psi2_w = w2_w*t2_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                        arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_1 = pow(norm(r_1), 3);
                                                        double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x2_gl_w(jj), 2);
                                                        double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 + x2_gl_w(jj), 2);
                                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1(ii)) * psi2_w; 
                                                    }
                                            }
                                        }
                                }
                            }
                            else if (c == 1) // East
                            {
                                arma::mat dT2_gauss = Lagrange::interpolationMatrix(x2_gauss, dx2_gl_w);
                                arma::vec xw_0 =  T2_gauss * wings[sD]->x.row(wings[sD]->nx-1).t();
                                arma::vec yw_0 =  T2_gauss * wings[sD]->y.row(wings[sD]->nx-1).t();
                                arma::vec xw_2 = dT2_gauss * wings[sD]->x.row(wings[sD]->nx-1).t();
                                arma::vec yw_2 = dT2_gauss * wings[sD]->y.row(wings[sD]->nx-1).t();
                                double w1_w = wings[sD]->phi1->weightFunction(1);
                                arma::mat  T2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat  T2_2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat dT2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                T2_w.col(0)   = wings[sD]->phi2->constant(wings[sD]->ny);
                                T2_2_w.col(0) = wings[sD]->phi2->constant(wings[sD]->ny);
                                dT2_w.col(0)  = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
                                T2_w.col(1)   = wings[sD]->phi2->linear(x2_gl);
                                T2_2_w.col(1) = wings[sD]->phi2->linear(dx2_gl);
                                dT2_w.col(1)  = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
                                for (size_t q = 1; q < wings[sD]->ny-1; q++)
                                {
                                    wings[sD]->phi2->next(q,  x2_gl, T2_w);
                                    wings[sD]->phi2->next(q, dx2_gl, T2_2_w);
                                    wings[sD]->phi2->nextDerivative(q, x2_gl, T2_w, dT2_w);
                                }
                                arma::vec cw2_w = wings[sD]->phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                                for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                        {
                                            double t1_w = wings[sD]->phi1->right(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                    arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x1_gl_w(ii), 2);
                                                    double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 - x1_gl_w(ii), 2);
                                                    for (size_t q = 0; q < wings[sD]->ny; q++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2_w(jj));
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw_0 *=-1;
                                    yw_2 *=-1;
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        {
                                            double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                            double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                            for (size_t p = 0; p < wings[sD]->nx; p++)
                                            {
                                                double t1_w = wings[sD]->phi1->right(p);
                                                double psi1_w = w1_w*t1_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                        arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_2 = pow(norm(r_2), 3);
                                                        double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x1_gl_w(ii), 2);
                                                        double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 - x1_gl_w(ii), 2);
                                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2(jj));
                                                    }
                                            }
                                        }
                                }
                            }
                            else if (c == 2) // North
                            {
                                arma::mat dT1_gauss = Lagrange::interpolationMatrix(x1_gauss, dx1_gl_w);
                                arma::vec xw_0 =  T1_gauss * wings[sD]->x.col(wings[sD]->ny-1);
                                arma::vec yw_0 =  T1_gauss * wings[sD]->y.col(wings[sD]->ny-1);
                                arma::vec xw_1 = dT1_gauss * wings[sD]->x.col(wings[sD]->ny-1);
                                arma::vec yw_1 = dT1_gauss * wings[sD]->y.col(wings[sD]->ny-1);
                                arma::mat T1_w  (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                arma::mat T1_1_w(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                arma::mat dT1_w (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                T1_w.col(0)   = wings[sD]->phi1->constant(wings[sD]->nx);
                                T1_1_w.col(0) = wings[sD]->phi1->constant(wings[sD]->nx);
                                dT1_w.col(0)  = wings[sD]->phi1->constantDerivative(wings[sD]->nx);
                                T1_w.col(1)   = wings[sD]->phi1->linear(x1_gl_w);
                                T1_1_w.col(1) = wings[sD]->phi1->linear(dx1_gl_w);
                                dT1_w.col(1)  = wings[sD]->phi1->linearDerivative(wings[sD]->nx);
                                for (size_t p = 1; p < wings[sD]->nx-1; p++)
                                {
                                    wings[sD]->phi1->next(p,  x1_gl_w, T1_w);
                                    wings[sD]->phi1->next(p, dx1_gl_w, T1_1_w);
                                    wings[sD]->phi1->nextDerivative(p, x1_gl_w, T1_w, dT1_w);
                                }
                                arma::vec cw1_w = wings[sD]->phi1->weightFunctionDerivativeFactor(dx1_gl_w);
                                double w2_w = wings[sD]->phi2->weightFunction(1);
                                for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                        {
                                            double t2_w = wings[sD]->phi2->right(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                    arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x2_gl_w(jj), 2);
                                                    double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 - x2_gl_w(jj), 2);
                                                    for (size_t p = 0; p < wings[sD]->nx; p++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) += (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1_w(ii)) * psi2_w;
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw_0 *=-1;
                                    yw_1 *=-1;
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        {
                                            double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                            double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                            for (size_t q = 0; q < wings[sD]->ny; q++)
                                            {
                                                double t2_w = wings[sD]->phi2->right(q);
                                                double psi2_w = w2_w*t2_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                        arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_1 = pow(norm(r_1), 3);
                                                        double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x2_gl_w(jj), 2);
                                                        double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 - x2_gl_w(jj), 2);
                                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) -= (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1(ii)) * psi2_w;
                                                    }
                                            }
                                        }
                                }
                            }
                            else // West
                            {
                                arma::mat dT2_gauss = Lagrange::interpolationMatrix(x2_gauss, dx2_gl_w);
                                arma::vec xw_0 =  T2_gauss * wings[sD]->x.row(0).t();
                                arma::vec yw_0 =  T2_gauss * wings[sD]->y.row(0).t();
                                arma::vec xw_2 = dT2_gauss * wings[sD]->x.row(0).t();
                                arma::vec yw_2 = dT2_gauss * wings[sD]->y.row(0).t();
                                double w1_w = wings[sD]->phi1->weightFunction(-1);
                                arma::mat  T2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat  T2_2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat dT2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                T2_w.col(0)   = wings[sD]->phi2->constant(wings[sD]->ny);
                                T2_2_w.col(0) = wings[sD]->phi2->constant(wings[sD]->ny);
                                dT2_w.col(0)  = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
                                T2_w.col(1)   = wings[sD]->phi2->linear(x2_gl);
                                T2_2_w.col(1) = wings[sD]->phi2->linear(dx2_gl);
                                dT2_w.col(1)  = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
                                for (size_t q = 1; q < wings[sD]->ny-1; q++)
                                {
                                    wings[sD]->phi2->next(q,  x2_gl, T2_w);
                                    wings[sD]->phi2->next(q, dx2_gl, T2_2_w);
                                    wings[sD]->phi2->nextDerivative(q, x2_gl, T2_w, dT2_w);
                                }
                                arma::vec cw2_w = wings[sD]->phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                                for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                        {
                                            double t1_w = wings[sD]->phi1->left(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                    arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x1_gl_w(ii), 2);
                                                    double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 + x1_gl_w(ii), 2);
                                                    for (size_t q = 0; q < wings[sD]->ny; q++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) += psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2_w(jj));
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw_0 *=-1;
                                    yw_2 *=-1;
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        {
                                            double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                            double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                            for (size_t p = 0; p < wings[sD]->nx; p++)
                                            {
                                                double t1_w = wings[sD]->phi1->left(p);
                                                double psi1_w = w1_w*t1_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                        arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_2 = pow(norm(r_2), 3);
                                                        double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x1_gl_w(ii), 2);
                                                        double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 + x1_gl_w(ii), 2);
                                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) -= psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2(jj));
                                                    }
                                            }
                                        }
                                }
                            }
                        }
            }
    }
    solve();
}