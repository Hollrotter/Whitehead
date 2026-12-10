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
        std::vector<fastgl::QuadPair> gl_x(wings[sD]->nx), gl_y(wings[sD]->ny);
        arma::vec x1_gl(wings[sD]->nx, arma::fill::none), x2_gl(wings[sD]->ny, arma::fill::none);
        for (size_t ii = 0; ii < wings[sD]->nx; ii++)
        {
            gl_x[ii] = fastgl::GLPair(wings[sD]->nx, ii+1);
            x1_gl(ii) =-gl_x[ii].x();
        }
        for (size_t jj = 0; jj < wings[sD]->ny; jj++)
        {
            gl_y[jj] = fastgl::GLPair(wings[sD]->ny, jj+1);
            x2_gl(jj) =-gl_y[jj].x();
        }
        auto [x_gl, y_gl] = Lagrange::TransfiniteQuadMap(x1_gl, x2_gl, wings[sD]->chi);
        auto [dx_gldx1, dx_gldx2, dy_gldx1, dy_gldx2] = Lagrange::TransfiniteQuadMetrics(x1_gl, x2_gl, wings[sD]->chi);
        arma::mat  T1(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        arma::mat dT1(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        T1.col(0)  = wings[sD]->phi1->constant(wings[sD]->nx);
        dT1.col(0) = wings[sD]->phi1->constantDerivative(wings[sD]->nx);
        T1.col(1)  = wings[sD]->phi1->linear(x1_gl);
        dT1.col(1) = wings[sD]->phi1->linearDerivative(wings[sD]->nx);
        for (size_t p = 1; p < wings[sD]->nx-1; p++)
        {
            wings[sD]->phi1->next(p, x1_gl, T1);
            wings[sD]->phi1->nextDerivative(p, x1_gl, T1, dT1);
        }
        arma::mat  T2(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
        arma::mat dT2(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
        T2.col(0)  = wings[sD]->phi2->constant(wings[sD]->ny);
        dT2.col(0) = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
        T2.col(1)  = wings[sD]->phi2->linear(x2_gl);
        dT2.col(1) = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
        for (size_t q = 1; q < wings[sD]->ny-1; q++)
        {
            wings[sD]->phi2->next(q, x2_gl, T2);
            wings[sD]->phi2->nextDerivative(q, x2_gl, T2, dT2);
        }
        arma::vec  w1 = wings[sD]->phi1->weightFunction(x1_gl);
        arma::vec dw1 = wings[sD]->phi1->weightFunctionDerivative(x1_gl);
        arma::vec  w2 = wings[sD]->phi2->weightFunction(x2_gl);
        arma::vec dw2 = wings[sD]->phi2->weightFunctionDerivative(x2_gl);
        arma::mat  psi1 = w1% T1;
        arma::mat dpsi1 = w1%dT1 + dw1%T1;
        arma::mat  psi2 = w2% T2;
        arma::mat dpsi2 = w2%dT2 + dw2%T2;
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
                                arma::vec::fixed<2> r = {x_gl(ii, jj) - xC(i, j), y_gl(ii, jj) - yC(i, j)};
                                double r3 = pow(norm(r), 3);
                                for (size_t q = 0; q < wings[sD]->ny; q++) // Loop over Polynomial 2-direction of source
                                    for (size_t p = 0; p < wings[sD]->nx; p++) // Loop over  Polynomial 1-direction of source
                                    {
                                        double dmudx1 = dpsi1(ii, p) *  psi2(jj, q);
                                        double dmudx2 =  psi1(ii, p) * dpsi2(jj, q);

                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= gl_x[ii].weight * gl_y[jj].weight / r3
                                            *(r(0)*(dy_gldx2(ii, jj)*dmudx1 - dy_gldx1(ii, jj)*dmudx2)
                                            - r(1)*(dx_gldx2(ii, jj)*dmudx1 - dx_gldx1(ii, jj)*dmudx2));
                                    }
                            }
                if (sym == Symmetry::y)
                {
                    y_gl     =-y_gl;
                    dy_gldx1 =-dy_gldx1;
                    dy_gldx2 =-dy_gldx2;
                    for (size_t jj = 0; jj < wings[sD]->ny; jj++) // Loop over Legendre nodes 2-direction of source
                        for (size_t ii = 0; ii < wings[sD]->nx; ii++) // Loop over Legendre nodes 1-direction of source
                            for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction of target
                                for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction of target
                                {
                                    size_t k = i+j*wings[tD]->nx;
                                    arma::vec::fixed<2> r = {x_gl(ii, jj) - xC(i, j), y_gl(ii, jj) - yC(i, j)};
                                    double r3 = pow(norm(r), 3);
                                    for (size_t q = 0; q < wings[sD]->ny; q++) // Loop over  Polynomial 2-direction of source
                                        for (size_t p = 0; p < wings[sD]->nx; p++) // Loop over Polynomial 1-direction of source
                                        {
                                            double dmudx1 = dpsi1(ii, p) *  psi2(jj, q);
                                            double dmudx2 =  psi1(ii, p) * dpsi2(jj, q);

                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += gl_x[ii].weight * gl_y[jj].weight / r3
                                                *(r(0)*(dy_gldx2(ii, jj)*dmudx1 - dy_gldx1(ii, jj)*dmudx2)
                                                - r(1)*(dx_gldx2(ii, jj)*dmudx1 - dx_gldx1(ii, jj)*dmudx2));
                                        }
                                }
                    y_gl     =-y_gl;
                    dy_gldx1 =-dy_gldx1;
                    dy_gldx2 =-dy_gldx2;
                }
                for (const Wake* w:wings[sD]->wakes)
                    for (size_t c = 0; c < 4; c++)
                        if (wings[sD]->chi[c] == w->chi)
                        {
                            std::vector<fastgl::QuadPair> gl_x_w(wings[sD]->nx), gl_y_w(wings[sD]->ny);
                            arma::vec x1_gl_w(wings[sD]->nx, arma::fill::none), x2_gl_w(wings[sD]->ny, arma::fill::none);
                            for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                            {
                                gl_x_w[ii] = fastgl::GLPair(wings[sD]->nx, ii+1);
                                x1_gl_w(ii) =-gl_x_w[ii].x();
                            }
                            for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                            {
                                gl_y_w[jj] = fastgl::GLPair(wings[sD]->ny, jj+1);
                                x2_gl_w(jj) =-gl_y_w[jj].x();
                            }
                            arma::vec x1_gauss = Chebyshev::gaussLobatto(wings[sD]->nx);
                            arma::vec x2_gauss = Chebyshev::gaussLobatto(wings[sD]->ny);
                            arma::mat T1_gauss = Lagrange::interpolationMatrix(x1_gauss, x1_gl_w);
                            arma::mat T2_gauss = Lagrange::interpolationMatrix(x2_gauss, x2_gl_w);
                            if (c == 0) // South
                            {
                                arma::vec xw = T1_gauss * wings[sD]->x.col(0);
                                arma::vec yw = T1_gauss * wings[sD]->y.col(0);
                                arma::mat  T1_w(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                arma::mat dT1_w(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                T1_w.col(0)  = wings[sD]->phi1->constant(wings[sD]->nx);
                                dT1_w.col(0) = wings[sD]->phi1->constantDerivative(wings[sD]->nx);
                                T1_w.col(1)  = wings[sD]->phi1->linear(x1_gl);
                                dT1_w.col(1) = wings[sD]->phi1->linearDerivative(wings[sD]->nx);
                                for (size_t p = 1; p < wings[sD]->nx-1; p++)
                                {
                                    wings[sD]->phi1->next(p, x1_gl, T1_w);
                                    wings[sD]->phi1->nextDerivative(p, x1_gl, T1_w, dT1_w);
                                }
                                arma::vec  w1_w = wings[sD]->phi1->weightFunction(x1_gl_w);
                                arma::vec dw1_w = wings[sD]->phi1->weightFunctionDerivative(x1_gl_w);
                                arma::mat dpsi1_w = w1_w%dT1_w + dw1_w%T1_w;
                                double w2_w = wings[sD]->phi2->weightFunction(-1);
                                for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        double xW = xw(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                        {
                                            double t2_w = wings[sD]->phi2->left(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r = {xW - xC(i, j), yw(ii) - yC(i, j)};
                                                    double r3 = pow(norm(r), 3);
                                                    for (size_t p = 0; p < wings[sD]->nx; p++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= gl_x_w[ii].weight*gl_y_w[jj].weight
                                                            *dpsi1_w(ii, p)*psi2_w*r(1)/pow(1 + x2_gl_w(jj), 2)/r3; 
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw *=-1;
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        {
                                            double xW = xw(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                            for (size_t q = 0; q < wings[sD]->ny; q++)
                                            {
                                                double t2_w = wings[sD]->phi2->left(q);
                                                double psi2_w = w2_w*t2_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r = {xW - xC(i, j), yw(ii) - yC(i, j)};
                                                        double r3 = pow(norm(r), 3);
                                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += gl_x_w[ii].weight*gl_y_w[jj].weight
                                                                *dpsi1_w(ii, p)*psi2_w*r(1)/pow(1 + x2_gl_w(jj), 2)/r3; 
                                                    }
                                            }
                                        }
                                }
                            }
                            else if (c == 1) // East
                            {
                                arma::vec xw = T2_gauss * wings[sD]->x.row(wings[sD]->nx-1).t();
                                arma::vec yw = T2_gauss * wings[sD]->y.row(wings[sD]->nx-1).t();
                                double w1_w = wings[sD]->phi1->weightFunction(1);
                                arma::mat  T2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat dT2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                T2_w.col(0)  = wings[sD]->phi2->constant(wings[sD]->ny);
                                dT2_w.col(0) = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
                                T2_w.col(1)  = wings[sD]->phi2->linear(x2_gl);
                                dT2_w.col(1) = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
                                for (size_t q = 1; q < wings[sD]->ny-1; q++)
                                {
                                    wings[sD]->phi2->next(q, x2_gl, T2_w);
                                    wings[sD]->phi2->nextDerivative(q, x2_gl, T2_w, dT2_w);
                                }
                                arma::vec  w2_w = wings[sD]->phi2->weightFunction(x2_gl_w);
                                arma::vec dw2_w = wings[sD]->phi2->weightFunctionDerivative(x2_gl_w);
                                arma::mat dpsi2_w = w2_w%dT2_w + dw2_w%T2_w;
                                for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                        double xW = xw(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                        {
                                            double t1_w = wings[sD]->phi1->right(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r = {xW - xC(i, j), yw(jj) - yC(i, j)};
                                                    double r3 = pow(norm(r), 3);
                                                    for (size_t q = 0; q < wings[sD]->ny; q++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= gl_x_w[ii].weight*gl_y_w[jj].weight
                                                            *psi1_w*dpsi2_w(jj, q)*r(1)/pow(1 - x1_gl_w(ii), 2)/r3;
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw *=-1;
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        {
                                            double xW = xw(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                            for (size_t p = 0; p < wings[sD]->nx; p++)
                                            {
                                                double t1_w = wings[sD]->phi1->right(p);
                                                double psi1_w = w1_w*t1_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r = {xW - xC(i, j), yw(jj) - yC(i, j)};
                                                        double r3 = pow(norm(r), 3);
                                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += gl_x_w[ii].weight*gl_y_w[jj].weight
                                                                *psi1_w*dpsi2_w(jj, q)*r(1)/pow(1 - x1_gl_w(ii), 2)/r3;
                                                    }
                                            }
                                        }
                                }
                            }
                            else if (c == 2) // North
                            {
                                arma::vec xw = T1_gauss * wings[sD]->x.col(wings[sD]->ny-1);
                                arma::vec yw = T1_gauss * wings[sD]->y.col(wings[sD]->ny-1);
                                arma::mat  T1_w(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                arma::mat dT1_w(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
                                T1_w.col(0)  = wings[sD]->phi1->constant(wings[sD]->nx);
                                dT1_w.col(0) = wings[sD]->phi1->constantDerivative(wings[sD]->nx);
                                T1_w.col(1)  = wings[sD]->phi1->linear(x1_gl);
                                dT1_w.col(1) = wings[sD]->phi1->linearDerivative(wings[sD]->nx);
                                for (size_t p = 1; p < wings[sD]->nx-1; p++)
                                {
                                    wings[sD]->phi1->next(p, x1_gl, T1_w);
                                    wings[sD]->phi1->nextDerivative(p, x1_gl, T1_w, dT1_w);
                                }
                                arma::vec  w1_w = wings[sD]->phi1->weightFunction(x1_gl_w);
                                arma::vec dw1_w = wings[sD]->phi1->weightFunctionDerivative(x1_gl_w);
                                arma::mat dpsi1_w = w1_w%dT1_w + dw1_w%T1_w;
                                double w2_w = wings[sD]->phi2->weightFunction(1);
                                for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        double xW = xw(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                        {
                                            double t2_w = wings[sD]->phi2->right(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r = {xW - xC(i, j), yw(ii) - yC(i, j)};
                                                    double r3 = pow(norm(r), 3);
                                                    for (size_t p = 0; p < wings[sD]->nx; p++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) += gl_x_w[ii].weight*gl_y_w[jj].weight
                                                            *dpsi1_w(ii, p)*psi2_w*r(1)/pow(1 - x2_gl_w(jj), 2)/r3;
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw *=-1;
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        {
                                            double xW = xw(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                            for (size_t q = 0; q < wings[sD]->ny; q++)
                                            {
                                                double t2_w = wings[sD]->phi2->right(q);
                                                double psi2_w = w2_w*t2_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r = {xW - xC(i, j), yw(ii) - yC(i, j)};
                                                        double r3 = pow(norm(r), 3);
                                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) -= gl_x_w[ii].weight*gl_y_w[jj].weight
                                                                *dpsi1_w(ii, p)*psi2_w*r(1)/pow(1 - x2_gl_w(jj), 2)/r3;
                                                    }
                                            }
                                        }
                                }
                            }
                            else // West
                            {
                                arma::vec xw = T2_gauss * wings[sD]->x.row(0).t();
                                arma::vec yw = T2_gauss * wings[sD]->y.row(0).t();
                                double w1_w = wings[sD]->phi1->weightFunction(-1);
                                arma::mat  T2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat dT2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                T2_w.col(0)  = wings[sD]->phi2->constant(wings[sD]->ny);
                                dT2_w.col(0) = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
                                T2_w.col(1)  = wings[sD]->phi2->linear(x2_gl);
                                dT2_w.col(1) = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
                                for (size_t q = 1; q < wings[sD]->ny-1; q++)
                                {
                                    wings[sD]->phi2->next(q, x2_gl, T2_w);
                                    wings[sD]->phi2->nextDerivative(q, x2_gl, T2_w, dT2_w);
                                }
                                arma::vec  w2_w = wings[sD]->phi2->weightFunction(x2_gl_w);
                                arma::vec dw2_w = wings[sD]->phi2->weightFunctionDerivative(x2_gl_w);
                                arma::mat dpsi2_w = w2_w%dT2_w + dw2_w%T2_w;
                                for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                        double xW = xw(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                        {
                                            double t1_w = wings[sD]->phi1->left(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<2> r = {xW - xC(i, j), yw(jj) - yC(i, j)};
                                                    double r3 = pow(norm(r), 3);
                                                    for (size_t q = 0; q < wings[sD]->ny; q++)
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) += gl_x_w[ii].weight*gl_y_w[jj].weight
                                                            *psi1_w*dpsi2_w(jj, q)*r(1)/pow(1 + x1_gl_w(ii), 2)/r3;
                                                }
                                        }
                                    }
                                if (sym == Symmetry::y)
                                {
                                    yw *=-1;
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        {
                                            double xW = xw(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                            for (size_t p = 0; p < wings[sD]->nx; p++)
                                            {
                                                double t1_w = wings[sD]->phi1->left(p);
                                                double psi1_w = w1_w*t1_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<2> r = {xW - xC(i, j), yw(jj) - yC(i, j)};
                                                        double r3 = pow(norm(r), 3);
                                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) -= gl_x_w[ii].weight*gl_y_w[jj].weight
                                                                *psi1_w*dpsi2_w(jj, q)*r(1)/pow(1 + x1_gl_w(ii), 2)/r3;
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