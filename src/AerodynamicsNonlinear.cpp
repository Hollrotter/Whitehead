#include "Aerodynamics.hpp"

void Aerodynamics::nonlinear()
{
    analysis = Analysis::nonlinear;
    for (auto &wing:wings)
    {
        wing->analysis = Analysis::nonlinear;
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
        arma::mat Tx_0 = Lagrange::interpolationMatrix(wings[sD]->x1,  x1_gl);
        arma::mat Ty_0 = Lagrange::interpolationMatrix(wings[sD]->x2,  x2_gl);
        arma::mat Tx_1 = Lagrange::interpolationMatrix(wings[sD]->x1, dx1_gl);
        arma::mat Ty_2 = Lagrange::interpolationMatrix(wings[sD]->x2, dx2_gl);
        arma::mat z_0_gl = Lagrange::interpolation2D(Tx_0, Ty_0, wings[sD]->z,  x1_gl,  x2_gl);
        arma::mat z_1_gl = Lagrange::interpolation2D(Tx_1, Ty_0, wings[sD]->z, dx1_gl,  x2_gl);
        arma::mat z_2_gl = Lagrange::interpolation2D(Tx_0, Ty_2, wings[sD]->z,  x1_gl, dx2_gl);
        arma::mat D1_0_gl = Lagrange::derivativeMatrix( x1_gl);
        arma::mat D2_0_gl = Lagrange::derivativeMatrix( x2_gl);
        arma::mat D1_1_gl = Lagrange::derivativeMatrix(dx1_gl);
        arma::mat D2_2_gl = Lagrange::derivativeMatrix(dx2_gl);
        arma::mat dz_0_gldx1 = D1_0_gl*z_0_gl;
        arma::mat dz_0_gldx2 = z_0_gl*D2_0_gl.t();
        arma::mat dz_1_gldx1 = D1_1_gl*z_1_gl;
        arma::mat dz_1_gldx2 = z_1_gl*D2_0_gl.t();
        arma::mat dz_2_gldx1 = D1_0_gl*z_2_gl;
        arma::mat dz_2_gldx2 = z_2_gl*D2_2_gl.t();
        auto [x_0_gl, y_0_gl] = Lagrange::TransfiniteQuadMap( x1_gl,  x2_gl, wings[sD]->chi);
        auto [x_1_gl, y_1_gl] = Lagrange::TransfiniteQuadMap(dx1_gl,  x2_gl, wings[sD]->chi);
        auto [x_2_gl, y_2_gl] = Lagrange::TransfiniteQuadMap( x1_gl, dx2_gl, wings[sD]->chi);
        auto [dx_0_gldx1, dx_0_gldx2, dy_0_gldx1, dy_0_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl,  x2_gl, wings[sD]->chi);
        auto [dx_1_gldx1, dx_1_gldx2, dy_1_gldx1, dy_1_gldx2] = Lagrange::TransfiniteQuadMetrics(dx1_gl,  x2_gl, wings[sD]->chi);
        auto [dx_2_gldx1, dx_2_gldx2, dy_2_gldx1, dy_2_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl, dx2_gl, wings[sD]->chi);
        arma::field<arma::mat> J0_gl = {{dx_0_gldx1, dx_0_gldx2}, {dy_0_gldx1, dy_0_gldx2}};
        arma::field<arma::mat> J1_gl = {{dx_1_gldx1, dx_1_gldx2}, {dy_1_gldx1, dy_1_gldx2}};
        arma::field<arma::mat> J2_gl = {{dx_2_gldx1, dx_2_gldx2}, {dy_2_gldx1, dy_2_gldx2}};
        arma::cube e_c_gl_0 = MetricCo(J0_gl);
        arma::cube e_c_gl_1 = MetricCo(J1_gl);
        arma::cube e_c_gl_2 = MetricCo(J2_gl);
        arma::mat e_gl_0 = e_c_gl_0.slice(0)%e_c_gl_0.slice(2) - pow(e_c_gl_0.slice(1), 2);
        arma::mat e_gl_1 = e_c_gl_1.slice(0)%e_c_gl_1.slice(2) - pow(e_c_gl_1.slice(1), 2);
        arma::mat e_gl_2 = e_c_gl_2.slice(0)%e_c_gl_2.slice(2) - pow(e_c_gl_2.slice(1), 2);
        arma::mat sqrt_a0 = sqrt(e_gl_0 + e_c_gl_0.slice(2)%pow(dz_0_gldx1, 2) - 2*e_c_gl_0.slice(1)%dz_0_gldx1%dz_0_gldx2 + e_c_gl_0.slice(0)%pow(dz_0_gldx2, 2));
        arma::mat sqrt_a1 = sqrt(e_gl_1 + e_c_gl_1.slice(2)%pow(dz_1_gldx1, 2) - 2*e_c_gl_1.slice(1)%dz_1_gldx1%dz_1_gldx2 + e_c_gl_1.slice(0)%pow(dz_1_gldx2, 2));
        arma::mat sqrt_a2 = sqrt(e_gl_2 + e_c_gl_2.slice(2)%pow(dz_2_gldx1, 2) - 2*e_c_gl_2.slice(1)%dz_2_gldx1%dz_2_gldx2 + e_c_gl_2.slice(0)%pow(dz_2_gldx2, 2));
        arma::vec cw1 = wings[sD]->phi1->weightFunctionDerivativeFactor(dx1_gl);
        arma::vec cw2 = wings[sD]->phi2->weightFunctionDerivativeFactor(dx2_gl);
        arma::mat  T1  (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        arma::mat  T1_1(wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        arma::mat dT1  (wings[sD]->nx, wings[sD]->nx, arma::fill::none);
        T1.col(0)    = wings[sD]->phi1->constant(wings[sD]->nx);
        T1_1.col(0)  = wings[sD]->phi1->constant(wings[sD]->nx);
        dT1.col(0)   = wings[sD]->phi1->constantDerivative(wings[sD]->nx);
        T1.col(1)    = wings[sD]->phi1->linear(x1_gl);
        T1_1.col(1)  = wings[sD]->phi1->linear(dx1_gl);
        dT1.col(1)   = wings[sD]->phi1->linearDerivative(wings[sD]->nx);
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
                arma::mat zC = wings[tD]->zC;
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
                    {
                        arma::vec::fixed<3> n0_gl = arma::vec::fixed<3>({dy_0_gldx1(ii, jj)*dz_0_gldx2(ii, jj)-dz_0_gldx1(ii, jj)*dy_0_gldx2(ii, jj),
                                                                         dz_0_gldx1(ii, jj)*dx_0_gldx2(ii, jj)-dx_0_gldx1(ii, jj)*dz_0_gldx2(ii, jj),
                                                                         dx_0_gldx1(ii, jj)*dy_0_gldx2(ii, jj)-dy_0_gldx1(ii, jj)*dx_0_gldx2(ii, jj)})/sqrt_a0(ii, jj);
                        arma::vec::fixed<3> n1_gl = arma::vec::fixed<3>({dy_1_gldx1(ii, jj)*dz_1_gldx2(ii, jj)-dz_1_gldx1(ii, jj)*dy_1_gldx2(ii, jj),
                                                                         dz_1_gldx1(ii, jj)*dx_1_gldx2(ii, jj)-dx_1_gldx1(ii, jj)*dz_1_gldx2(ii, jj),
                                                                         dx_1_gldx1(ii, jj)*dy_1_gldx2(ii, jj)-dy_1_gldx1(ii, jj)*dx_1_gldx2(ii, jj)})/sqrt_a1(ii, jj);
                        arma::vec::fixed<3> n2_gl = arma::vec::fixed<3>({dy_2_gldx1(ii, jj)*dz_2_gldx2(ii, jj)-dz_2_gldx1(ii, jj)*dy_2_gldx2(ii, jj),
                                                                         dz_2_gldx1(ii, jj)*dx_2_gldx2(ii, jj)-dx_2_gldx1(ii, jj)*dz_2_gldx2(ii, jj),
                                                                         dx_2_gldx1(ii, jj)*dy_2_gldx2(ii, jj)-dy_2_gldx1(ii, jj)*dx_2_gldx2(ii, jj)})/sqrt_a2(ii, jj);
                        arma::mat::fixed<3, 2> J0_red = {{dy_0_gldx2(ii, jj)*n0_gl(2) - n0_gl(1)*dz_0_gldx2(ii, jj), n0_gl(1)*dz_0_gldx1(ii, jj) - dy_0_gldx1(ii, jj)*n0_gl(2)},
                                                         {dz_0_gldx2(ii, jj)*n0_gl(0) - n0_gl(2)*dx_0_gldx2(ii, jj), n0_gl(2)*dx_0_gldx1(ii, jj) - dz_0_gldx1(ii, jj)*n0_gl(0)},
                                                         {dx_0_gldx2(ii, jj)*n0_gl(1) - n0_gl(0)*dy_0_gldx2(ii, jj), n0_gl(0)*dy_0_gldx1(ii, jj) - dx_0_gldx1(ii, jj)*n0_gl(1)}};
                        arma::vec::fixed<3> J1_red = {dy_1_gldx2(ii, jj)*n1_gl(2) - n1_gl(1)*dz_1_gldx2(ii, jj),
                                                      dz_1_gldx2(ii, jj)*n1_gl(0) - n1_gl(2)*dx_1_gldx2(ii, jj),
                                                      dx_1_gldx2(ii, jj)*n1_gl(1) - n1_gl(0)*dy_1_gldx2(ii, jj)};
                        arma::vec::fixed<3> J2_red = {n2_gl(1)*dz_2_gldx1(ii, jj) - dy_2_gldx1(ii, jj)*n2_gl(2),
                                                      n2_gl(2)*dx_2_gldx1(ii, jj) - dz_2_gldx1(ii, jj)*n2_gl(0),
                                                      n2_gl(0)*dy_2_gldx1(ii, jj) - dx_2_gldx1(ii, jj)*n2_gl(1)};
                        for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction of target
                            for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction of target
                            {
                                size_t k = i+j*wings[tD]->nx;
                                arma::vec::fixed<3> r_0 = {x_0_gl(ii, jj) - xC(i, j), y_0_gl(ii, jj) - yC(i, j), z_0_gl(ii, jj) - zC(i, j)};
                                arma::vec::fixed<3> r_1 = {x_1_gl(ii, jj) - xC(i, j), y_1_gl(ii, jj) - yC(i, j), z_1_gl(ii, jj) - zC(i, j)};
                                arma::vec::fixed<3> r_2 = {x_2_gl(ii, jj) - xC(i, j), y_2_gl(ii, jj) - yC(i, j), z_2_gl(ii, jj) - zC(i, j)};
                                double r3_0 = pow(norm(r_0), 3);
                                double r3_1 = pow(norm(r_1), 3);
                                double r3_2 = pow(norm(r_2), 3);
                                for (size_t q = 0; q < wings[sD]->ny; q++) // Loop over Polynomial 2-direction
                                    for (size_t p = 0; p < wings[sD]->nx; p++) // Loop over Polynomial 1-direction
                                    {
                                        double dmu0dx1 = dT1(ii, p) *  T2(jj, q);
                                        double dmu0dx2 =  T1(ii, p) * dT2(jj, q);
                                        double dmu1dx1 = T1_1(ii, p) * T2(jj, q)   * cw1(ii);
                                        double dmu2dx2 = T1(ii, p)   * T2_2(jj, q) * cw2(jj);
                                        arma::vec::fixed<2> dmu0dxi = {dmu0dx1, dmu0dx2};
                                        arma::vec::fixed<3> gradmu0 = J0_red*dmu0dxi;
                                        arma::vec::fixed<3> gradmu1 = J1_red*dmu1dx1;
                                        arma::vec::fixed<3> gradmu2 = J2_red*dmu2dx2;
                                        arma::vec::fixed<3> gamma_gl_0 = cross(gradmu0, n0_gl);
                                        arma::vec::fixed<3> gamma_gl_1 = cross(gradmu1, n1_gl);
                                        arma::vec::fixed<3> gamma_gl_2 = cross(gradmu2, n2_gl);

                                        arma::vec q0_mu =  w1_gl(ii) *  w2_gl(jj) * cross(gamma_gl_0, r_0)/r3_0;
                                        arma::vec q1_mu = dw1_gl(ii) *  w2_gl(jj) * cross(gamma_gl_1, r_1)/r3_1;
                                        arma::vec q2_mu =  w1_gl(ii) * dw2_gl(jj) * cross(gamma_gl_2, r_2)/r3_2;
                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= dot(q0_mu+q1_mu+q2_mu, wings[tD]->nC.row(k));
                                    }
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
                    arma::field<arma::mat> J0_gl_s = {{dx_0_gldx1, dx_0_gldx2}, {dy_0_gldx1, dy_0_gldx2}};
                    arma::field<arma::mat> J1_gl_s = {{dx_1_gldx1, dx_1_gldx2}, {dy_1_gldx1, dy_1_gldx2}};
                    arma::field<arma::mat> J2_gl_s = {{dx_2_gldx1, dx_2_gldx2}, {dy_2_gldx1, dy_2_gldx2}};
                    arma::cube e_c_gl_0s = MetricCo(J0_gl_s);
                    arma::cube e_c_gl_1s = MetricCo(J1_gl_s);
                    arma::cube e_c_gl_2s = MetricCo(J2_gl_s);
                    arma::mat e_gl_0s = e_c_gl_0s.slice(0)%e_c_gl_0s.slice(2) - pow(e_c_gl_0s.slice(1), 2);
                    arma::mat e_gl_1s = e_c_gl_1s.slice(0)%e_c_gl_1s.slice(2) - pow(e_c_gl_1s.slice(1), 2);
                    arma::mat e_gl_2s = e_c_gl_2s.slice(0)%e_c_gl_2s.slice(2) - pow(e_c_gl_2s.slice(1), 2);
                    arma::mat sqrt_a_0s = sqrt(e_gl_0s + e_c_gl_0s.slice(2)%pow(dz_0_gldx1, 2) - 2*e_c_gl_0s.slice(1)%dz_0_gldx1%dz_0_gldx2 + e_c_gl_0s.slice(0)%pow(dz_0_gldx2, 2));
                    arma::mat sqrt_a_1s = sqrt(e_gl_1s + e_c_gl_1s.slice(2)%pow(dz_1_gldx1, 2) - 2*e_c_gl_1s.slice(1)%dz_1_gldx1%dz_1_gldx2 + e_c_gl_1s.slice(0)%pow(dz_1_gldx2, 2));
                    arma::mat sqrt_a_2s = sqrt(e_gl_2s + e_c_gl_2s.slice(2)%pow(dz_2_gldx1, 2) - 2*e_c_gl_2s.slice(1)%dz_2_gldx1%dz_2_gldx2 + e_c_gl_2s.slice(0)%pow(dz_2_gldx2, 2));
                    for (size_t jj = 0; jj < wings[sD]->ny; jj++) // Loop over Legendre nodes 2-direction of source
                        for (size_t ii = 0; ii < wings[sD]->nx; ii++) // Loop over Legendre nodes 1-direction of source
                        {
                            arma::vec::fixed<3> n0_gl = arma::vec::fixed<3>({dy_0_gldx1(ii, jj)*dz_0_gldx2(ii, jj)-dz_0_gldx1(ii, jj)*dy_0_gldx2(ii, jj),
                                                                             dz_0_gldx1(ii, jj)*dx_0_gldx2(ii, jj)-dx_0_gldx1(ii, jj)*dz_0_gldx2(ii, jj),
                                                                             dx_0_gldx1(ii, jj)*dy_0_gldx2(ii, jj)-dy_0_gldx1(ii, jj)*dx_0_gldx2(ii, jj)})/sqrt_a0(ii, jj);
                            arma::vec::fixed<3> n1_gl = arma::vec::fixed<3>({dy_1_gldx1(ii, jj)*dz_1_gldx2(ii, jj)-dz_1_gldx1(ii, jj)*dy_1_gldx2(ii, jj),
                                                                             dz_1_gldx1(ii, jj)*dx_1_gldx2(ii, jj)-dx_1_gldx1(ii, jj)*dz_1_gldx2(ii, jj),
                                                                             dx_1_gldx1(ii, jj)*dy_1_gldx2(ii, jj)-dy_1_gldx1(ii, jj)*dx_1_gldx2(ii, jj)})/sqrt_a1(ii, jj);
                            arma::vec::fixed<3> n2_gl = arma::vec::fixed<3>({dy_2_gldx1(ii, jj)*dz_2_gldx2(ii, jj)-dz_2_gldx1(ii, jj)*dy_2_gldx2(ii, jj),
                                                                             dz_2_gldx1(ii, jj)*dx_2_gldx2(ii, jj)-dx_2_gldx1(ii, jj)*dz_2_gldx2(ii, jj),
                                                                             dx_2_gldx1(ii, jj)*dy_2_gldx2(ii, jj)-dy_2_gldx1(ii, jj)*dx_2_gldx2(ii, jj)})/sqrt_a2(ii, jj);
                            arma::mat::fixed<3, 2> J0_red = {{dy_0_gldx2(ii, jj)*n0_gl(2) - n0_gl(1)*dz_0_gldx2(ii, jj), n0_gl(1)*dz_0_gldx1(ii, jj) - dy_0_gldx1(ii, jj)*n0_gl(2)},
                                                             {dz_0_gldx2(ii, jj)*n0_gl(0) - n0_gl(2)*dx_0_gldx2(ii, jj), n0_gl(2)*dx_0_gldx1(ii, jj) - dz_0_gldx1(ii, jj)*n0_gl(0)},
                                                             {dx_0_gldx2(ii, jj)*n0_gl(1) - n0_gl(0)*dy_0_gldx2(ii, jj), n0_gl(0)*dy_0_gldx1(ii, jj) - dx_0_gldx1(ii, jj)*n0_gl(1)}};
                            arma::vec::fixed<3> J1_red = {dy_1_gldx2(ii, jj)*n1_gl(2) - n1_gl(1)*dz_1_gldx2(ii, jj),
                                                          dz_1_gldx2(ii, jj)*n1_gl(0) - n1_gl(2)*dx_1_gldx2(ii, jj),
                                                          dx_1_gldx2(ii, jj)*n1_gl(1) - n1_gl(0)*dy_1_gldx2(ii, jj)};
                            arma::vec::fixed<3> J2_red = {n2_gl(1)*dz_2_gldx1(ii, jj) - dy_2_gldx1(ii, jj)*n2_gl(2),
                                                          n2_gl(2)*dx_2_gldx1(ii, jj) - dz_2_gldx1(ii, jj)*n2_gl(0),
                                                          n2_gl(0)*dy_2_gldx1(ii, jj) - dx_2_gldx1(ii, jj)*n2_gl(1)};
                            for (size_t q = 0; q < wings[sD]->ny; q++) // Loop over Polynomial 2-direction
                                for (size_t p = 0; p < wings[sD]->nx; p++) // Loop over Polynomial 1-direction
                                {
                                    double dmu0dx1 = dT1(ii, p) *  T2(jj, q);
                                    double dmu0dx2 =  T1(ii, p) * dT2(jj, q);
                                    double dmu1dx1 = T1_1(ii, p) * T2(jj, q)   * cw1(ii);
                                    double dmu2dx2 = T1(ii, p)   * T2_2(jj, q) * cw2(jj);
                                    arma::vec::fixed<2> dmu0dxi = {dmu0dx1, dmu0dx2};
                                    arma::vec::fixed<3> gradmu0 = J0_red*dmu0dxi;
                                    arma::vec::fixed<3> gradmu1 = J1_red*dmu1dx1;
                                    arma::vec::fixed<3> gradmu2 = J2_red*dmu2dx2;
                                    arma::vec::fixed<3> gamma_gl_0 = cross(gradmu0, n0_gl);
                                    arma::vec::fixed<3> gamma_gl_1 = cross(gradmu1, n1_gl);
                                    arma::vec::fixed<3> gamma_gl_2 = cross(gradmu2, n2_gl);
                                    for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction of target
                                        for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction of target
                                        {
                                            size_t k = i+j*wings[tD]->nx;
                                            arma::vec::fixed<3> r_0 = {x_0_gl(ii, jj) - xC(i, j), y_0_gl(ii, jj) - yC(i, j), z_0_gl(ii, jj) - zC(i, j)};
                                            arma::vec::fixed<3> r_1 = {x_1_gl(ii, jj) - xC(i, j), y_1_gl(ii, jj) - yC(i, j), z_1_gl(ii, jj) - zC(i, j)};
                                            arma::vec::fixed<3> r_2 = {x_2_gl(ii, jj) - xC(i, j), y_2_gl(ii, jj) - yC(i, j), z_2_gl(ii, jj) - zC(i, j)};
                                            double r3_0 = pow(norm(r_0), 3);
                                            double r3_1 = pow(norm(r_1), 3);
                                            double r3_2 = pow(norm(r_2), 3);
                                            arma::vec q0_mu =  w1_gl(ii) *  w2_gl(jj) * cross(gamma_gl_0, r_0)/r3_0;
                                            arma::vec q1_mu = dw1_gl(ii) *  w2_gl(jj) * cross(gamma_gl_1, r_1)/r3_1;
                                            arma::vec q2_mu =  w1_gl(ii) * dw2_gl(jj) * cross(gamma_gl_2, r_2)/r3_2;
                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += dot(q0_mu+q1_mu+q2_mu, wings[tD]->nC.row(k));
                                        }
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
                            arma::mat D1_gauss = Chebyshev::derivativeMatrix(x1_gauss, Derivative::first);
                            arma::mat D2_gauss = Chebyshev::derivativeMatrix(x2_gauss, Derivative::first);
                            arma::mat dxdx1_gauss = D1_gauss * wings[sD]->x;
                            arma::mat dydx1_gauss = D1_gauss * wings[sD]->y;
                            arma::mat dzdx1_gauss = D1_gauss * wings[sD]->z;
                            arma::mat dxdx2_gauss = wings[sD]->x * D2_gauss.t();
                            arma::mat dydx2_gauss = wings[sD]->y * D2_gauss.t();
                            arma::mat dzdx2_gauss = wings[sD]->z * D2_gauss.t();
                            arma::mat T1_gauss = Lagrange::interpolationMatrix(x1_gauss, x1_gl_w);
                            arma::mat T2_gauss = Lagrange::interpolationMatrix(x2_gauss, x2_gl_w);
                            if (c == 0) // South
                            {
                                arma::mat dT1_gauss = Lagrange::interpolationMatrix(x1_gauss, dx1_gl_w);
                                arma::vec xw_0    =  T1_gauss * wings[sD]->x.col(0);
                                arma::vec xw_1    = dT1_gauss * wings[sD]->x.col(0);
                                arma::vec yw_0    =  T1_gauss * wings[sD]->y.col(0);
                                arma::vec yw_1    = dT1_gauss * wings[sD]->y.col(0);
                                arma::vec zw_0    =  T1_gauss * wings[sD]->z.col(0);
                                arma::vec zw_1    = dT1_gauss * wings[sD]->z.col(0);
                                arma::vec dxdx1_0 =  T1_gauss *  dxdx1_gauss.col(0);
                                arma::vec dxdx1_1 = dT1_gauss *  dxdx1_gauss.col(0);
                                arma::vec dydx1_0 =  T1_gauss *  dydx1_gauss.col(0);
                                arma::vec dydx1_1 = dT1_gauss *  dydx1_gauss.col(0);
                                arma::vec dzdx1_0 =  T1_gauss *  dzdx1_gauss.col(0);
                                arma::vec dzdx1_1 = dT1_gauss *  dzdx1_gauss.col(0);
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
                                {
                                    arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                    arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        double zW_0 = zw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                        double zW_1 = zw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                        double dxdx2 =-pow(1 + x2_gl_w(jj),-2);
                                        // dydx2 = 0;
                                        double dzdx2 =-tan(wings[sD]->alpha)/pow(1 + x2_gl_w(jj), 2);
                                        arma::vec::fixed<3> e_2 = {dxdx2, 0, dzdx2};
                                        double e_11_0 = dot(e_1_0, e_1_0);
                                        double e_11_1 = dot(e_1_1, e_1_1);
                                        double e_12_0 = dot(e_1_0, e_2);
                                        double e_12_1 = dot(e_1_1, e_2);
                                        double e_22   = dot(e_2,   e_2);
                                        double e0 = e_11_0*e_22 - pow(e_12_0, 2);
                                        double e1 = e_11_1*e_22 - pow(e_12_1, 2);
                                        double sqrt_A0 = sqrt(e0 + e_22*pow(dzdx1_0(ii), 2) - 2*e_12_0*dzdx1_0(ii)*dzdx2 + e_11_0*pow(dzdx2, 2));
                                        double sqrt_A1 = sqrt(e1 + e_22*pow(dzdx1_1(ii), 2) - 2*e_12_1*dzdx1_1(ii)*dzdx2 + e_11_1*pow(dzdx2, 2));
                                        arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({dydx1_0(ii)*dzdx2,
                                                                                        dzdx1_0(ii)*dxdx2-dxdx1_0(ii)*dzdx2,
                                                                                       -dydx1_0(ii)*dxdx2})/sqrt_A0;
                                        arma::vec::fixed<3> n1_W = arma::vec::fixed<3>({dydx1_1(ii)*dzdx2,
                                                                                        dzdx1_1(ii)*dxdx2-dxdx1_1(ii)*dzdx2,
                                                                                       -dydx1_1(ii)*dxdx2})/sqrt_A1;
                                        arma::vec::fixed<3> J0_red = {-n0_W(1)*dzdx2,
                                                                       n0_W(0)*dzdx2 - dxdx2*n0_W(2),
                                                                       n0_W(1)*dxdx2};
                                        arma::vec::fixed<3> J1_red = {-n1_W(1)*dzdx2,
                                                                       n1_W(0)*dzdx2 - dxdx2*n1_W(2),
                                                                       n1_W(1)*dxdx2};
                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                        {
                                            double t2_w = wings[sD]->phi2->left(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    for (size_t p = 0; p < wings[sD]->nx; p++)
                                                    {
                                                        double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                        double dmudxi_1 = T1_1_w(ii, p) * cw1_w(ii) * psi2_w;
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                        arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= dot(q0_mu+q1_mu, wings[tD]->nC.row(k)); 
                                                    }
                                                }
                                        }
                                    }
                                }
                                if (sym == Symmetry::y)
                                {
                                    yw_0    *=-1;
                                    yw_1    *=-1;
                                    dydx1_0 *=-1;
                                    dydx1_1 *=-1;
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                        arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                        arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                        for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        {
                                            double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                            double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                            double zW_0 = zw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                            double zW_1 = zw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                            double dxdx2 =-pow(1 + x2_gl_w(jj),-2);
                                            // dydx2 = 0;
                                            double dzdx2 =-tan(wings[sD]->alpha)/pow(1 + x2_gl_w(jj), 2);
                                            arma::vec::fixed<3> e_2 = {dxdx2, 0, dzdx2};
                                            double e_11_0 = dot(e_1_0, e_1_0);
                                            double e_11_1 = dot(e_1_1, e_1_1);
                                            double e_12_0 = dot(e_1_0, e_2);
                                            double e_12_1 = dot(e_1_1, e_2);
                                            double e_22   = dot(e_2,   e_2);
                                            double e0 = e_11_0*e_22 - pow(e_12_0, 2);
                                            double e1 = e_11_1*e_22 - pow(e_12_1, 2);
                                            double sqrt_A0 = sqrt(e0 + e_22*pow(dzdx1_0(ii), 2) - 2*e_12_0*dzdx1_0(ii)*dzdx2 + e_11_0*pow(dzdx2, 2));
                                            double sqrt_A1 = sqrt(e1 + e_22*pow(dzdx1_1(ii), 2) - 2*e_12_1*dzdx1_1(ii)*dzdx2 + e_11_1*pow(dzdx2, 2));
                                            arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({dydx1_0(ii)*dzdx2,
                                                                                            dzdx1_0(ii)*dxdx2-dxdx1_0(ii)*dzdx2,
                                                                                           -dydx1_0(ii)*dxdx2})/sqrt_A0;
                                            arma::vec::fixed<3> n1_W = arma::vec::fixed<3>({dydx1_1(ii)*dzdx2,
                                                                                            dzdx1_1(ii)*dxdx2-dxdx1_1(ii)*dzdx2,
                                                                                           -dydx1_1(ii)*dxdx2})/sqrt_A1;
                                            arma::vec::fixed<3> J0_red = {-n0_W(1)*dzdx2,
                                                                           n0_W(0)*dzdx2 - dxdx2*n0_W(2),
                                                                           n0_W(1)*dxdx2};
                                            arma::vec::fixed<3> J1_red = {-n1_W(1)*dzdx2,
                                                                           n1_W(0)*dzdx2 - dxdx2*n1_W(2),
                                                                           n1_W(1)*dxdx2};
                                            for (size_t q = 0; q < wings[sD]->ny; q++)
                                            {
                                                double t2_w = wings[sD]->phi2->left(q);
                                                double psi2_w = w2_w*t2_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                        arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_1 = pow(norm(r_1), 3);
                                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                                        {
                                                            double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                            double dmudxi_1 = T1_1_w(ii, p) * cw1_w(ii) * psi2_w;
                                                            arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                            arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                            arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                            arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                            arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                            arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += dot(q0_mu+q1_mu, wings[tD]->nC.row(k));
                                                        }
                                                    }
                                            }
                                        }
                                    }
                                }
                            }
                            else if (c == 1) // East
                            {
                                arma::mat dT2_gauss = Lagrange::interpolationMatrix(x2_gauss, dx2_gl_w);
                                arma::vec xw_0    =  T2_gauss * wings[sD]->x.row(wings[sD]->nx-1).t();
                                arma::vec xw_2    = dT2_gauss * wings[sD]->x.row(wings[sD]->nx-1).t();
                                arma::vec yw_0    =  T2_gauss * wings[sD]->y.row(wings[sD]->nx-1).t();
                                arma::vec yw_2    = dT2_gauss * wings[sD]->y.row(wings[sD]->nx-1).t();
                                arma::vec zw_0    =  T2_gauss * wings[sD]->z.row(wings[sD]->nx-1).t();
                                arma::vec zw_2    = dT2_gauss * wings[sD]->z.row(wings[sD]->nx-1).t();
                                arma::vec dxdx2_0 =  T2_gauss *  dxdx2_gauss.row(wings[sD]->nx-1).t();
                                arma::vec dxdx2_2 = dT2_gauss *  dxdx2_gauss.row(wings[sD]->nx-1).t();
                                arma::vec dydx2_0 =  T2_gauss *  dydx2_gauss.row(wings[sD]->nx-1).t();
                                arma::vec dydx2_2 = dT2_gauss *  dydx2_gauss.row(wings[sD]->nx-1).t();
                                arma::vec dzdx2_0 =  T2_gauss *  dzdx2_gauss.row(wings[sD]->nx-1).t();
                                arma::vec dzdx2_2 = dT2_gauss *  dzdx2_gauss.row(wings[sD]->nx-1).t();
                                double w1_w = wings[sD]->phi1->weightFunction(1);
                                arma::mat  T2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat  T2_2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat dT2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                T2_w.col(0)   = wings[sD]->phi2->constant(wings[sD]->ny);
                                T2_2_w.col(0) = wings[sD]->phi2->constant(wings[sD]->ny);
                                dT2_w.col(0)  = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
                                T2_w.col(1)   = wings[sD]->phi2->linear(x2_gl_w);
                                T2_2_w.col(1) = wings[sD]->phi2->linear(dx2_gl_w);
                                dT2_w.col(1)  = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
                                for (size_t q = 1; q < wings[sD]->ny-1; q++)
                                {
                                    wings[sD]->phi2->next(q,  x2_gl_w, T2_w);
                                    wings[sD]->phi2->next(q, dx2_gl_w, T2_2_w);
                                    wings[sD]->phi2->nextDerivative(q, x2_gl_w, T2_w, dT2_w);
                                }
                                arma::vec cw2_w = wings[sD]->phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                                for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                {
                                    arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                    arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        double zW_0 = zw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                        double zW_2 = zw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                        double dxdx1 = 1/pow(1 - x1_gl_w(ii), 2);
                                        // dydx1 = 0
                                        double dzdx1 = tan(wings[sD]->alpha)/pow(1 - x1_gl_w(ii), 2);
                                        arma::vec::fixed<3> e_1 = {dxdx1, 0, dzdx1};
                                        double e_11   = dot(e_1,   e_1);
                                        double e_12_0 = dot(e_1,   e_2_0);
                                        double e_12_2 = dot(e_1,   e_2_2);
                                        double e_22_0 = dot(e_2_0, e_2_0);
                                        double e_22_2 = dot(e_2_2, e_2_2);
                                        double e0 = e_11*e_22_0 - pow(e_12_0, 2);
                                        double e2 = e_11*e_22_2 - pow(e_12_2, 2);
                                        double sqrt_A0 = sqrt(e0 + e_22_0*pow(dzdx1, 2) - 2*e_12_0*dzdx1*dzdx2_0(jj) + e_11*pow(dzdx2_0(jj), 2));
                                        double sqrt_A2 = sqrt(e2 + e_22_2*pow(dzdx1, 2) - 2*e_12_2*dzdx1*dzdx2_2(jj) + e_11*pow(dzdx2_2(jj), 2));
                                        arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({-dzdx1*dydx2_0(jj),
                                                                                         dzdx1*dxdx2_0(jj)-dxdx1*dzdx2_0(jj),
                                                                                         dxdx1*dydx2_0(jj)})/sqrt_A0;
                                        arma::vec::fixed<3> n2_W = arma::vec::fixed<3>({-dzdx1*dydx2_2(jj),
                                                                                         dzdx1*dxdx2_2(jj)-dxdx1*dzdx2_2(jj),
                                                                                         dxdx1*dydx2_2(jj)})/sqrt_A2;
                                        arma::vec::fixed<3> J0_red = {dzdx1*n0_W(1),
                                                                      dxdx1*n0_W(2) - n0_W(0)*dzdx1,
                                                                     -dxdx1*n0_W(1)};
                                        arma::vec::fixed<3> J2_red = {dzdx1*n2_W(1),
                                                                      dxdx1*n2_W(2) - n2_W(0)*dzdx1,
                                                                     -dxdx1*n2_W(1)};
                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                        {
                                            double t1_w = wings[sD]->phi1->right(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    for (size_t q = 0; q < wings[sD]->ny; q++)
                                                    {
                                                        double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                        double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2_w(jj);
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                        arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= dot(q0_mu+q2_mu, wings[tD]->nC.row(k));
                                                    }
                                                }
                                        }
                                    }
                                }
                                if (sym == Symmetry::y)
                                {
                                    yw_0    *=-1;
                                    yw_2    *=-1;
                                    dydx2_0 *=-1;
                                    dydx2_2 *=-1;
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                        arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                        for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        {
                                            double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                            double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                            double zW_0 = zw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                            double zW_2 = zw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                            double dxdx1 = 1/pow(1 - x1_gl_w(ii), 2);
                                            // dydx1 = 0
                                            double dzdx1 = tan(wings[sD]->alpha)/pow(1 - x1_gl_w(ii), 2);
                                            arma::vec::fixed<3> e_1 = {dxdx1, 0, dzdx1};
                                            double e_11 = dot(e_1, e_1);
                                            double e_12_0 = dot(e_1,   e_2_0);
                                            double e_12_2 = dot(e_1,   e_2_2);
                                            double e_22_0 = dot(e_2_0, e_2_0);
                                            double e_22_2 = dot(e_2_2, e_2_2);
                                            double e0 = e_11*e_22_0 - pow(e_12_0, 2);
                                            double e2 = e_11*e_22_2 - pow(e_12_2, 2);
                                            double sqrt_A0 = sqrt(e0 + e_22_0*pow(dzdx1, 2) - 2*e_12_0*dzdx1*dzdx2_0(jj) + e_11*pow(dzdx2_0(jj), 2));
                                            double sqrt_A2 = sqrt(e2 + e_22_2*pow(dzdx1, 2) - 2*e_12_2*dzdx1*dzdx2_2(jj) + e_11*pow(dzdx2_2(jj), 2));
                                            arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({-dzdx1*dydx2_0(jj),
                                                                                             dzdx1*dxdx2_0(jj)-dxdx1*dzdx2_0(jj),
                                                                                             dxdx1*dydx2_0(jj)})/sqrt_A0;
                                            arma::vec::fixed<3> n2_W = arma::vec::fixed<3>({-dzdx1*dydx2_2(jj),
                                                                                             dzdx1*dxdx2_2(jj)-dxdx1*dzdx2_2(jj),
                                                                                             dxdx1*dydx2_2(jj)})/sqrt_A2;
                                            arma::vec::fixed<3> J0_red = {dzdx1*n0_W(1),
                                                                          dxdx1*n0_W(2) - n0_W(0)*dzdx1,
                                                                         -dxdx1*n0_W(1)};
                                            arma::vec::fixed<3> J2_red = {dzdx1*n2_W(1),
                                                                          dxdx1*n2_W(2) - n2_W(0)*dzdx1,
                                                                         -dxdx1*n2_W(1)};
                                            for (size_t p = 0; p < wings[sD]->nx; p++)
                                            {
                                                double t1_w = wings[sD]->phi1->right(p);
                                                double psi1_w = w1_w*t1_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                        arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_2 = pow(norm(r_2), 3);
                                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                                        {
                                                            double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                            double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2_w(jj);
                                                            arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                            arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                            arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                            arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                            arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                            arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += dot(q0_mu+q2_mu, wings[tD]->nC.row(k));
                                                        }
                                                    }
                                            }
                                        }
                                    }
                                }
                            }
                            else if (c == 2) // North
                            {
                                arma::mat dT1_gauss = Lagrange::interpolationMatrix(x1_gauss, dx1_gl_w);
                                arma::vec xw_0    =  T1_gauss * wings[sD]->x.col(wings[sD]->ny-1);
                                arma::vec xw_1    = dT1_gauss * wings[sD]->x.col(wings[sD]->ny-1);
                                arma::vec yw_0    =  T1_gauss * wings[sD]->y.col(wings[sD]->ny-1);
                                arma::vec yw_1    = dT1_gauss * wings[sD]->y.col(wings[sD]->ny-1);
                                arma::vec zw_0    =  T1_gauss * wings[sD]->z.col(wings[sD]->ny-1);
                                arma::vec zw_1    = dT1_gauss * wings[sD]->z.col(wings[sD]->ny-1);
                                arma::vec dxdx1_0 =  T1_gauss *  dxdx1_gauss.col(wings[sD]->ny-1);
                                arma::vec dxdx1_1 = dT1_gauss *  dxdx1_gauss.col(wings[sD]->ny-1);
                                arma::vec dydx1_0 =  T1_gauss *  dydx1_gauss.col(wings[sD]->ny-1);
                                arma::vec dydx1_1 = dT1_gauss *  dydx1_gauss.col(wings[sD]->ny-1);
                                arma::vec dzdx1_0 =  T1_gauss *  dzdx1_gauss.col(wings[sD]->ny-1);
                                arma::vec dzdx1_1 = dT1_gauss *  dzdx1_gauss.col(wings[sD]->ny-1);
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
                                {
                                    arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                    arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        double zW_0 = zw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                        double zW_1 = zw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                        double dxdx2 = 1/pow(1 - x2_gl_w(jj), 2);
                                        // dydx2 = 0
                                        double dzdx2 = tan(wings[sD]->alpha)/pow(1 - x2_gl_w(jj), 2);
                                        arma::vec::fixed<3> e_2 = {dxdx2, 0, dzdx2};
                                        double e_11_0 = dot(e_1_0, e_1_0);
                                        double e_11_1 = dot(e_1_1, e_1_1);
                                        double e_12_0 = dot(e_1_0, e_2);
                                        double e_12_1 = dot(e_1_1, e_2);
                                        double e_22   = dot(e_2,   e_2);
                                        double e0 = e_11_0*e_22 - pow(e_12_0, 2);
                                        double e1 = e_11_1*e_22 - pow(e_12_1, 2);
                                        double sqrt_A0 = sqrt(e0 + e_22*pow(dzdx1_0(ii), 2) - 2*e_12_0*dzdx1_0(ii)*dzdx2 + e_11_0*pow(dzdx2, 2));
                                        double sqrt_A1 = sqrt(e1 + e_22*pow(dzdx1_1(ii), 2) - 2*e_12_1*dzdx1_1(ii)*dzdx2 + e_11_1*pow(dzdx2, 2));
                                        arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({dydx1_0(ii)*dzdx2,
                                                                                        dzdx1_0(ii)*dxdx2-dxdx1_0(ii)*dzdx2,
                                                                                       -dydx1_0(ii)*dxdx2})/sqrt_A0;
                                        arma::vec::fixed<3> n1_W = arma::vec::fixed<3>({dydx1_1(ii)*dzdx2,
                                                                                        dzdx1_1(ii)*dxdx2-dxdx1_1(ii)*dzdx2,
                                                                                       -dydx1_1(ii)*dxdx2})/sqrt_A1;
                                        arma::vec::fixed<3> J0_red = {-dzdx2*n0_W(1),
                                                                       dzdx2*n0_W(0) - dxdx2*n0_W(2),
                                                                       dxdx2*n0_W(1)};
                                        arma::vec::fixed<3> J1_red = {-dzdx2*n1_W(1),
                                                                       dzdx2*n1_W(0) - dxdx2*n1_W(2),
                                                                       dxdx2*n1_W(1)};
                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                        {
                                            double t2_w = wings[sD]->phi2->right(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    for (size_t p = 0; p < wings[sD]->nx; p++)
                                                    {
                                                        double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                        double dmudxi_1 = T1_1_w(ii, p) * cw1_w(ii) * psi2_w;
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                        arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= dot(q0_mu+q1_mu, wings[tD]->nC.row(k));
                                                    }
                                                }
                                        }
                                    }
                                }
                                if (sym == Symmetry::y)
                                {
                                    yw_0    *=-1;
                                    yw_1    *=-1;
                                    dydx1_0 *=-1;
                                    dydx1_1 *=-1;
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                    arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                    arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                        for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                        {
                                            double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                            double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                            double zW_0 = zw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                            double zW_1 = zw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(wings[sD]->alpha)/2;
                                            double dxdx2 = 1/pow(1 - x2_gl_w(jj), 2);
                                            // dydx2 = 0
                                            double dzdx2 = tan(wings[sD]->alpha)/pow(1 - x2_gl_w(jj), 2);
                                            arma::vec::fixed<3> e_2 = {dxdx2, 0, dzdx2};
                                            double e_11_0 = dot(e_1_0, e_1_0);
                                            double e_11_1 = dot(e_1_1, e_1_1);
                                            double e_12_0 = dot(e_1_0, e_2);
                                            double e_12_1 = dot(e_1_1, e_2);
                                            double e_22   = dot(e_2,   e_2);
                                            double e0 = e_11_0*e_22 - pow(e_12_0, 2);
                                            double e1 = e_11_1*e_22 - pow(e_12_1, 2);
                                            double sqrt_A0 = sqrt(e0 + e_22*pow(dzdx1_0(ii), 2) - 2*e_12_0*dzdx1_0(ii)*dzdx2 + e_11_0*pow(dzdx2, 2));
                                            double sqrt_A1 = sqrt(e1 + e_22*pow(dzdx1_1(ii), 2) - 2*e_12_1*dzdx1_1(ii)*dzdx2 + e_11_1*pow(dzdx2, 2));
                                            arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({dydx1_0(ii)*dzdx2,
                                                                                            dzdx1_0(ii)*dxdx2-dxdx1_0(ii)*dzdx2,
                                                                                           -dydx1_0(ii)*dxdx2})/sqrt_A0;
                                            arma::vec::fixed<3> n1_W = arma::vec::fixed<3>({dydx1_1(ii)*dzdx2,
                                                                                            dzdx1_1(ii)*dxdx2-dxdx1_1(ii)*dzdx2,
                                                                                           -dydx1_1(ii)*dxdx2})/sqrt_A1;
                                            arma::vec::fixed<3> J0_red = {-dzdx2*n0_W(1),
                                                                           dzdx2*n0_W(0) - dxdx2*n0_W(2),
                                                                           dxdx2*n0_W(1)};
                                            arma::vec::fixed<3> J1_red = {-dzdx2*n1_W(1),
                                                                           dzdx2*n1_W(0) - dxdx2*n1_W(2),
                                                                           dxdx2*n1_W(1)};
                                            for (size_t q = 0; q < wings[sD]->ny; q++)
                                            {
                                                double t2_w = wings[sD]->phi2->right(q);
                                                double psi2_w = w2_w*t2_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                        arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_1 = pow(norm(r_1), 3);
                                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                                        {
                                                            double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                            double dmudxi_1 = T1_1_w(ii, p) * cw1_w(ii) * psi2_w;
                                                            arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                            arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                            arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                            arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                            arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                            arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += dot(q0_mu+q1_mu, wings[tD]->nC.row(k));
                                                        }
                                                    }
                                            }
                                        }
                                    }
                                }
                            }
                            else // West
                            {
                                arma::mat dT2_gauss = Lagrange::interpolationMatrix(x2_gauss, dx2_gl_w);
                                arma::vec xw_0    =  T2_gauss * wings[sD]->x.row(0).t();
                                arma::vec xw_2    = dT2_gauss * wings[sD]->x.row(0).t();
                                arma::vec yw_0    =  T2_gauss * wings[sD]->y.row(0).t();
                                arma::vec yw_2    = dT2_gauss * wings[sD]->y.row(0).t();
                                arma::vec zw_0    =  T2_gauss * wings[sD]->z.row(0).t();
                                arma::vec zw_2    = dT2_gauss * wings[sD]->z.row(0).t();
                                arma::vec dxdx2_0 =  T2_gauss *  dxdx2_gauss.row(0).t();
                                arma::vec dxdx2_2 = dT2_gauss *  dxdx2_gauss.row(0).t();
                                arma::vec dydx2_0 =  T2_gauss *  dydx2_gauss.row(0).t();
                                arma::vec dydx2_2 = dT2_gauss *  dydx2_gauss.row(0).t();
                                arma::vec dzdx2_0 =  T2_gauss *  dzdx2_gauss.row(0).t();
                                arma::vec dzdx2_2 = dT2_gauss *  dzdx2_gauss.row(0).t();
                                double w1_w = wings[sD]->phi1->weightFunction(-1);
                                arma::mat  T2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat  T2_2_w(wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                arma::mat dT2_w  (wings[sD]->ny, wings[sD]->ny, arma::fill::none);
                                T2_w.col(0)   = wings[sD]->phi2->constant(wings[sD]->ny);
                                T2_2_w.col(0) = wings[sD]->phi2->constant(wings[sD]->ny);
                                dT2_w.col(0)  = wings[sD]->phi2->constantDerivative(wings[sD]->ny);
                                T2_w.col(1)   = wings[sD]->phi2->linear(x2_gl_w);
                                T2_2_w.col(1) = wings[sD]->phi2->linear(dx2_gl_w);
                                dT2_w.col(1)  = wings[sD]->phi2->linearDerivative(wings[sD]->ny);
                                for (size_t q = 1; q < wings[sD]->ny-1; q++)
                                {
                                    wings[sD]->phi2->next(q,  x2_gl_w, T2_w);
                                    wings[sD]->phi2->next(q, dx2_gl_w, T2_2_w);
                                    wings[sD]->phi2->nextDerivative(q, x2_gl_w, T2_w, dT2_w);
                                }
                                arma::vec cw2_w = wings[sD]->phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                                for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                {
                                    arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                    arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                    for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        double zW_0 = zw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                        double zW_2 = zw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                        double dxdx1 =-1/pow(1 + x1_gl_w(ii), 2);
                                        // dydx1 = 0
                                        double dzdx1 =-tan(wings[sD]->alpha)/pow(1 + x1_gl_w(ii), 2);
                                        arma::vec::fixed<3> e_1 = {dxdx1, 0, dzdx1};
                                        double e_11 = dot(e_1, e_1);
                                        double e_12_0 = dot(e_1,   e_2_0);
                                        double e_12_2 = dot(e_1,   e_2_2);
                                        double e_22_0 = dot(e_2_0, e_2_0);
                                        double e_22_2 = dot(e_2_2, e_2_2);
                                        double e0 = e_11*e_22_0 - pow(e_12_0, 2);
                                        double e2 = e_11*e_22_2 - pow(e_12_2, 2);
                                        double sqrt_A0 = sqrt(e0 + e_22_0*pow(dzdx1, 2) - 2*e_12_0*dzdx1*dzdx2_0(jj) + e_11*pow(dzdx2_0(jj), 2));
                                        double sqrt_A2 = sqrt(e2 + e_22_2*pow(dzdx1, 2) - 2*e_12_2*dzdx1*dzdx2_2(jj) + e_11*pow(dzdx2_2(jj), 2));
                                        arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({-dzdx1*dydx2_0(jj),
                                                                                         dzdx1*dxdx2_0(jj)-dxdx1*dzdx2_0(jj),
                                                                                         dxdx1*dydx2_0(jj)})/sqrt_A0;
                                        arma::vec::fixed<3> n2_W = arma::vec::fixed<3>({-dzdx1*dydx2_2(jj),
                                                                                         dzdx1*dxdx2_2(jj)-dxdx1*dzdx2_2(jj),
                                                                                         dxdx1*dydx2_2(jj)})/sqrt_A2;
                                        arma::vec::fixed<3> J0_red = {dzdx1*n0_W(1),
                                                                      dxdx1*n0_W(2) - n0_W(0)*dzdx1,
                                                                     -dxdx1*n0_W(1)};
                                        arma::vec::fixed<3> J2_red = {dzdx1*n2_W(1),
                                                                      dxdx1*n2_W(2) - n2_W(0)*dzdx1,
                                                                     -dxdx1*n2_W(1)};
                                        for (size_t p = 0; p < wings[sD]->nx; p++)
                                        {
                                            double t1_w = wings[sD]->phi1->left(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*wings[tD]->nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    for (size_t q = 0; q < wings[sD]->ny; q++)
                                                    {
                                                        double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                        double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2_w(jj);
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                        arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                        bw(tD, sD)(k, p+q*wings[sD]->nx) -= dot(q0_mu+q2_mu, wings[tD]->nC.row(k));
                                                    }
                                                }
                                        }
                                    }
                                }
                                if (sym == Symmetry::y)
                                {
                                    yw_0    *=-1;
                                    yw_2    *=-1;
                                    dydx2_0 *=-1;
                                    dydx2_2 *=-1;
                                    for (size_t jj = 0; jj < wings[sD]->ny; jj++)
                                    {
                                        arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                        arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                        for (size_t ii = 0; ii < wings[sD]->nx; ii++)
                                        {
                                            double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                            double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                            double zW_0 = zw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                            double zW_2 = zw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(wings[sD]->alpha)/2;
                                            double dxdx1 =-1/pow(1 + x1_gl_w(ii), 2);
                                            // dydx1 = 0
                                            double dzdx1 =-tan(wings[sD]->alpha)/pow(1 + x1_gl_w(ii), 2);
                                            arma::vec::fixed<3> e_1 = {dxdx1, 0, dzdx1};
                                            double e_11 = dot(e_1, e_1);
                                            double e_12_0 = dot(e_1,   e_2_0);
                                            double e_12_2 = dot(e_1,   e_2_2);
                                            double e_22_0 = dot(e_2_0, e_2_0);
                                            double e_22_2 = dot(e_2_2, e_2_2);
                                            double e0 = e_11*e_22_0 - pow(e_12_0, 2);
                                            double e2 = e_11*e_22_2 - pow(e_12_2, 2);
                                            double sqrt_A0 = sqrt(e0 + e_22_0*pow(dzdx1, 2) - 2*e_12_0*dzdx1*dzdx2_0(jj) + e_11*pow(dzdx2_0(jj), 2));
                                            double sqrt_A2 = sqrt(e2 + e_22_2*pow(dzdx1, 2) - 2*e_12_2*dzdx1*dzdx2_2(jj) + e_11*pow(dzdx2_2(jj), 2));
                                            arma::vec::fixed<3> n0_W = arma::vec::fixed<3>({-dzdx1*dydx2_0(jj),
                                                                                             dzdx1*dxdx2_0(jj)-dxdx1*dzdx2_0(jj),
                                                                                             dxdx1*dydx2_0(jj)})/sqrt_A0;
                                            arma::vec::fixed<3> n2_W = arma::vec::fixed<3>({-dzdx1*dydx2_2(jj),
                                                                                             dzdx1*dxdx2_2(jj)-dxdx1*dzdx2_2(jj),
                                                                                             dxdx1*dydx2_2(jj)})/sqrt_A2;
                                            arma::vec::fixed<3> J0_red = {dzdx1*n0_W(1),
                                                                          dxdx1*n0_W(2) - n0_W(0)*dzdx1,
                                                                         -dxdx1*n0_W(1)};
                                            arma::vec::fixed<3> J2_red = {dzdx1*n2_W(1),
                                                                          dxdx1*n2_W(2) - n2_W(0)*dzdx1,
                                                                         -dxdx1*n2_W(1)};
                                            for (size_t p = 0; p < wings[sD]->nx; p++)
                                            {
                                                double t1_w = wings[sD]->phi1->left(p);
                                                double psi1_w = w1_w*t1_w;
                                                for (size_t j = j_min; j < j_max; j++)
                                                    for (size_t i = i_min; i < i_max; i++)
                                                    {
                                                        size_t k = i + j*wings[tD]->nx;
                                                        arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                        arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                        double r3_0 = pow(norm(r_0), 3);
                                                        double r3_2 = pow(norm(r_2), 3);
                                                        for (size_t q = 0; q < wings[sD]->ny; q++)
                                                        {
                                                            double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                            double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2_w(jj);
                                                            arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                            arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                            arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                            arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                            arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                            arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                            bw(tD, sD)(k, p+q*wings[sD]->nx) += dot(q0_mu+q2_mu, wings[tD]->nC.row(k)); 
                                                        }
                                                    }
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