#include "Wing.hpp"

arma::vec Wing::externalContour(double x_min, double x_max, double y_min, double y_max, double eta_1, double eta_2, arma::vec theta)
{
    arma::vec rho(n_theta, arma::fill::none);
    for (size_t n = 0; n < n_theta; n++)
        if ((-arma::datum::pi < theta(n) && theta(n) <=-arma::datum::pi/2) || (arma::datum::pi < theta(n) && theta(n) <= 3*arma::datum::pi/2))
            rho(n) = std::min(fabs((x_min-eta_1)/cos(theta(n))), fabs((y_min-eta_2)/sin(theta(n))));
        else if ((-arma::datum::pi/2 < theta(n) && theta(n) <= 0) || (3*arma::datum::pi/2 < theta(n) && theta(n) <= 2*arma::datum::pi))
            rho(n) = std::min(fabs((x_max-eta_1)/cos(theta(n))), fabs((y_min-eta_2)/sin(theta(n))));
        else if (0 < theta(n) && theta(n) <= arma::datum::pi/2)
            rho(n) = std::min(fabs((x_max-eta_1)/cos(theta(n))), fabs((y_max-eta_2)/sin(theta(n))));
        else
            rho(n) = std::min(fabs((x_min-eta_1)/cos(theta(n))), fabs((y_max-eta_2)/sin(theta(n))));
    return rho;
}

std::tuple<arma::mat, arma::mat, arma::mat> Wing::externalContour(double x_min, double x_max, double y_min, double y_max, double eta_1, double eta_2)
{
    arma::mat  theta(n_theta, 4, arma::fill::none);
    arma::mat    rho(n_theta, 4, arma::fill::none);
    arma::mat weight(n_theta, 4, arma::fill::none);

    double theta_1 = atan((y_max-eta_2)/(x_max-eta_1));
    double theta_2 = atan((eta_1-x_min)/(y_max-eta_2)) + 0.5*arma::datum::pi;
    double theta_3 = atan((eta_2-y_min)/(eta_1-x_min)) +     arma::datum::pi;
    double theta_4 = atan((x_max-eta_1)/(eta_2-y_min)) + 1.5*arma::datum::pi;

    for (size_t n = 0; n < n_theta; n++)
    {
        fastgl::QuadPair gl = fastgl::GLPair(n_theta, n+1);

        theta(n, 0) = (1 - gl.x()) * (theta_1 - theta_4+arma::datum::tau)/2 + theta_4-arma::datum::tau;
        theta(n, 1) = (1 - gl.x()) * (theta_2 - theta_1)/2 + theta_1;
        theta(n, 2) = (1 - gl.x()) * (theta_3 - theta_2)/2 + theta_2;
        theta(n, 3) = (1 - gl.x()) * (theta_4 - theta_3)/2 + theta_3;

        rho(n, 0) = (x_max - eta_1)/cos(theta(n, 0));
        rho(n, 1) = (y_max - eta_2)/cos(theta(n, 1)-0.5*arma::datum::pi);
        rho(n, 2) = (eta_1 - x_min)/cos(theta(n, 2)-    arma::datum::pi);
        rho(n, 3) = (eta_2 - y_min)/cos(theta(n, 3)-1.5*arma::datum::pi);

        weight(n, 0) = gl.weight * (theta_1 - theta_4+arma::datum::tau)/2;
        weight(n, 1) = gl.weight * (theta_2 - theta_1)/2;
        weight(n, 2) = gl.weight * (theta_3 - theta_2)/2;
        weight(n, 3) = gl.weight * (theta_4 - theta_3)/2;
    }

    return {theta, rho, weight};
}

/**
 * @brief 
 * 
 */
void Wing::aerodynamicMatrix()
{
    auto [J11, J12, J21, J22] = Lagrange::TransfiniteQuadMetrics(xi_1, xi_2, chi);
    arma::mat dJ11dxi_1 = D1*J11;
    arma::mat dJ11dxi_2 = J11*D2.t();
    arma::mat dJ12dxi_1 = dJ11dxi_2;
    arma::mat dJ12dxi_2 = J12*D2.t();
    arma::mat dJ21dxi_1 = D1*J21;
    arma::mat dJ22dxi_1 = D1*J22;
    arma::mat dJ22dxi_2 = J22*D2.t();
    arma::mat dJ21dxi_2 = dJ22dxi_1;
    size_t i_min = 0, i_max = nx, j_min = 0, j_max = ny;
    if (phi1->basis == Basis::T || phi1->basis == Basis::PA)
        i_min = 1;
    if (phi1->basis == Basis::T || phi1->basis == Basis::PB)
        i_max = nx-1;
    if (phi2->basis == Basis::T || phi2->basis == Basis::PA)
        j_min = 1;
    if (phi2->basis == Basis::T || phi2->basis == Basis::PB)
        j_max = ny-1;

    arma::vec x_left (nx, arma::fill::none), x_right(nx, arma::fill::none);
    arma::vec y_lower(ny, arma::fill::none), y_upper(ny, arma::fill::none);

    #pragma omp parallel for
    for (size_t i = i_min; i < i_max; i++)
    {
        x_left(i)  = std::max(-1., xi_1(i)-delta/2);
        x_right(i) = std::min(xi_1(i)+delta/2,  1.);

        if (i == i_min)
            x_left(i)  =-1;
        if (i == i_max-1)
            x_right(i) = 1;

        if (phi1->basis != Basis::T)
        {
            if (x_left(i) == -1.)
                x_right(i) = std::min(2*xi_1(i)+1, 1.);
            else if (x_right(i) == 1.)
                x_left(i)  = std::max(-1., 2*xi_1(i)-1);
        }
    }
    #pragma omp parallel for
    for (size_t j = j_min; j < j_max; j++)
    {
        y_lower(j) = std::max(-1., xi_2(j)-delta/2);
        y_upper(j) = std::min(xi_2(j)+delta/2,  1.);

        if (j == j_min)
            y_lower(j) =-1;
        if (j == j_max-1)
            y_upper(j) = 1;

        if (phi2->basis != Basis::T)
        {
            if (y_lower(j) == -1.)
                y_upper(j) = std::min(2*xi_2(j)+1, 1.);
            else if (y_upper(j) == 1.)
                y_lower(j) = std::max(-1., 2*xi_2(j)-1);
        }
    }

    auto [c1, d1] = phi1->powerSeriesWeight();
    auto [c2, d2] = phi2->powerSeriesWeight();

    auto [f1, df1] = phi1->powerSeries();
    auto [f2, df2] = phi2->powerSeries();

    switch (analysis)
    {
        case Analysis::linear:
        {
            #pragma omp parallel for
            for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction
                for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction
                {
                    arma::vec::fixed<2> dXdxi_1       = {J11(i, j), J21(i, j)};
                    arma::vec::fixed<2> dXdxi_2       = {J12(i, j), J22(i, j)};
                    arma::vec::fixed<2> d2Xdxi_12     = {dJ11dxi_1(i, j), dJ21dxi_1(i, j)};
                    arma::vec::fixed<2> d2Xdxi_1dxi_2 = {dJ11dxi_2(i, j), dJ22dxi_1(i, j)};
                    arma::vec::fixed<2> d2Xdxi_22     = {dJ12dxi_2(i, j), dJ22dxi_2(i, j)};

                    auto [theta, rho_tilde, weight] = externalContour(x_left(i), x_right(i), y_lower(j), y_upper(j), xi_1(i), xi_2(j));
                    arma::cube cT(n_theta, 4, std::max({nx, ny, phi1->m, phi2->m})+1, arma::fill::none);
                    arma::cube sT(n_theta, 4, std::max({nx, ny, phi1->m, phi2->m})+1, arma::fill::none);
                    cT.slice(0).fill(1);
                    sT.slice(0).fill(1);
                    cT.slice(1) = cos(theta);
                    sT.slice(1) = sin(theta);
                    for (size_t ii = 2; ii < cT.n_slices; ii++)
                    {
                        cT.slice(ii) = cT.slice(ii-1)%cT.slice(1);
                        sT.slice(ii) = sT.slice(ii-1)%sT.slice(1);
                    }
                    size_t k = i+j*nx;
                    for (size_t q = 0; q < ny; q++) // Loop over Polynomial 2-direction
                        for (size_t p = 0; p < nx; p++) // Loop over Polynomial 1-direction
                            for (size_t quarter = 0; quarter < 4; quarter++)
                            {
                                arma::mat dmudxi_1(n_theta, p+q+phi1->m+phi2->m+1), dmudxi_2(n_theta, p+q+phi1->m+phi2->m+1);
                                arma::mat F1(n_theta, p+1, arma::fill::none), F3(n_theta, p, arma::fill::none);
                                arma::mat F2(n_theta, q+1, arma::fill::none), F4(n_theta, q, arma::fill::none);
                                arma::mat Fc1(n_theta, phi1->m+1, arma::fill::none), Fc2(n_theta, phi2->m+1, arma::fill::none);
                                arma::mat Fd1(n_theta, phi1->m+1, arma::fill::none), Fd2(n_theta, phi2->m+1, arma::fill::none);
                                for (size_t s = 0; s < p; s++)
                                {
                                    F1.col(s) =  f1(p)(i, s) * cT.slice(s).col(quarter);
                                    F3.col(s) = df1(p)(i, s) * cT.slice(s).col(quarter);
                                }
                                F1.col(p) = f1(p)(i, p) * cT.slice(p).col(quarter);
                                for (size_t t = 0; t < q; t++)
                                {
                                    F2.col(t) =  f2(q)(j, t) * sT.slice(t).col(quarter);
                                    F4.col(t) = df2(q)(j, t) * sT.slice(t).col(quarter);
                                }
                                F2.col(q) = f2(q)(j, q) * sT.slice(q).col(quarter);
                                for (size_t k1 = 0; k1 <= phi1->m; k1++)
                                {
                                    Fc1.col(k1) = c1(i, k1) * cT.slice(k1).col(quarter);
                                    Fd1.col(k1) = d1(i, k1) * cT.slice(k1).col(quarter);
                                }
                                for (size_t k2 = 0; k2 <= phi2->m; k2++)
                                {
                                    Fc2.col(k2) = c2(j, k2) * sT.slice(k2).col(quarter);
                                    Fd2.col(k2) = d2(j, k2) * sT.slice(k2).col(quarter);
                                }
                                for (size_t s = 0; s <= p; s++)
                                    for (size_t t = 0; t <= q; t++)
                                    {
                                        arma::vec F12 = F1.col(s) % F2.col(t);
                                        for (size_t k2 = 0; k2 <= phi2->m; k2++)
                                        {
                                            arma::vec Fc12 = Fc2.col(k2) % F12;
                                            arma::vec Fd12 = Fd2.col(k2) % F12;
                                            for (size_t k1 = 0; k1 <= phi1->m; k1++)
                                            {
                                                dmudxi_1.col(s+t+k1+k2) += Fd1.col(k1) % Fc12;
                                                dmudxi_2.col(s+t+k1+k2) += Fc1.col(k1) % Fd12;
                                            }
                                        }
                                    }

                                if (p > 0 || q > 0)
                                    for (size_t k2 = 0; k2 <= phi2->m; k2++)
                                        for (size_t k1 = 0; k1 <= phi1->m; k1++)
                                        {
                                            arma::vec F12 = Fc1.col(k1) % Fc2.col(k2);
                                            for (size_t s = 0; s < p; s++)
                                            {
                                                arma::vec F123 = F3.col(s) % F12;
                                                for (size_t t = 0; t <= q; t++)
                                                    dmudxi_1.col(s+t+k1+k2) += F2.col(t) % F123;
                                            }
                                            for (size_t t = 0; t < q; t++)
                                            {
                                                arma::vec F124 = F4.col(t) % F12;
                                                for (size_t s = 0; s <= p; s++)
                                                    dmudxi_2.col(s+t+k1+k2) += F1.col(s) % F124;
                                            }
                                        }
                                arma::mat gammax = J11(i, j)*dmudxi_2 - J12(i, j)*dmudxi_1;
                                arma::mat gammay = J21(i, j)*dmudxi_2 - J22(i, j)*dmudxi_1;
                                for (size_t n = 0; n < n_theta; n++)
                                {
                                    arma::vec::fixed<2> A_t = dXdxi_1*cT(n, quarter, 1) + dXdxi_2*sT(n, quarter, 1);
                                    arma::vec::fixed<2> B_t = d2Xdxi_12*cT(n, quarter, 2)/2 + d2Xdxi_1dxi_2*cT(n, quarter, 1)*sT(n, quarter, 1) + d2Xdxi_22*sT(n, quarter, 2)/2;
                                    double C_t = dot(A_t, B_t);
                                    double A_abs = norm(A_t);
                                    double A3 = pow(A_abs, 3);
                                    double A5 = pow(A_abs, 5);
                                    arma::vec::fixed<2> C1 = A_t/A3;
                                    arma::vec::fixed<2> C2 = B_t/A3 - 3*A_t*C_t/A5;
                                    arma::vec::fixed<2> C3 =-3*B_t*C_t/A5;
                                    double F_1 = gammax(n, 0)*C1(1) - gammay(n, 0)*C1(0);
                                    double F_2 = gammax(n, 0)*C2(1) - gammay(n, 0)*C2(0);
                                    double F_3 = gammax(n, 0)*C3(1) - gammay(n, 0)*C3(0);
                                    A(k, p+q*nx) += weight(n, quarter)*F_1*log(rho_tilde(n, quarter)*A_abs);
                                    A(k, p+q*nx) += weight(n, quarter)*F_2*rho_tilde(n, quarter);
                                    A(k, p+q*nx) += weight(n, quarter)*F_3*pow(rho_tilde(n, quarter), 2)/2;
                                    for (size_t ii = 1; ii < dmudxi_1.n_cols; ii++)
                                    {
                                        F_1 = gammax(n, ii)*C1(1) - gammay(n, ii)*C1(0);
                                        F_2 = gammax(n, ii)*C2(1) - gammay(n, ii)*C2(0);
                                        F_3 = gammax(n, ii)*C3(1) - gammay(n, ii)*C3(0);
                                        A(k, p+q*nx) += weight(n, quarter)*F_1*pow(rho_tilde(n, quarter), ii)/ii;
                                        A(k, p+q*nx) += weight(n, quarter)*F_2*pow(rho_tilde(n, quarter), ii+1)/(ii+1);
                                        A(k, p+q*nx) += weight(n, quarter)*F_3*pow(rho_tilde(n, quarter), ii+2)/(ii+2);
                                    }
                                }
                            }
                    size_t c = 1;
                    if (x_left(i) == -1. && x_right(i) < 1. && y_lower(j) == -1. && y_upper(j) == 1.)
                        integralRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*ny, x_right(i));
                    else if (x_left(i)  > -1. && x_right(i) == 1. && y_lower(j) == -1. && y_upper(j) == 1.)
                        integralLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*ny, x_left(i));
                    else if (x_left(i) == -1. && x_right(i) == 1. && y_lower(j) == -1. &&  y_upper(j) < 1.)
                        integralUpper(i, j, c*nx, c*std::ceil((1-y_upper(j))/2*ny), y_upper(j));
                    else if (x_left(i) == -1. && x_right(i) == 1. && y_lower(j) >  -1. && y_upper(j) == 1.)
                        integralLower(i, j, c*nx, c*std::ceil((y_lower(j)+1)/2*ny), y_lower(j));
                    else if (x_left(i) == -1. && y_lower(j) == -1.)
                    {
                        integralUpper(i, j, c*nx, c*std::ceil((1-y_upper(j))/2*ny), y_upper(j));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                    else if (x_left(i) == -1. && y_upper(j) == 1.)
                    {
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*ny, x_right(i));
                    }
                    else if (x_right(i) == 1. && y_lower(j) == -1.)
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*ny, x_left(i));
                    }
                    else if (x_right(i) == 1. && y_upper(j) == 1.)
                    {
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLower(i, j, c*nx, c*std::ceil((y_lower(j)+1)/2*ny), y_lower(j));
                    }
                    else if (x_left(i) == -1.)
                    {
                        integralUpper(i, j, c*nx, c*std::ceil((1-y_upper(j))/2*ny), y_upper(j));
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                    else if (x_right(i) == 1.)
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLower(i, j, c*nx, c*std::ceil((y_lower(j)+1)/2*ny), y_lower(j));
                    }
                    else if (y_lower(j) == -1.)
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*ny, x_left(i));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                    else if (y_upper(j) == 1.)
                    {
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*ny, x_right(i));
                    }
                    else
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                }
            for (const Wake* w:wakes)
                for (size_t c = 0; c < 4; c++)
                    if (chi[c] == w->chi)
                    {
                        arma::vec x1_gl_w(nx, arma::fill::none), x2_gl_w(ny, arma::fill::none);
                        arma::vec w1_gl_w(nx, arma::fill::none), w2_gl_w(ny, arma::fill::none);
                        arma::vec dx1_gl_w, dw1_gl_w, dx2_gl_w, dw2_gl_w;
                        if (c == 1 || c == 3)
                        {
                            for (size_t ii = 0; ii < nx; ii++)
                            {
                                fastgl::QuadPair gl_x_w = fastgl::GLPair(nx, ii+1);
                                x1_gl_w(ii) =-gl_x_w.x();
                                w1_gl_w(ii) = gl_x_w.weight;
                            }
                            x2_gl_w  = phi2->xg;
                            w2_gl_w  = phi2->wg;
                            dx2_gl_w = phi2->dxg;
                            dw2_gl_w = phi2->dwg;
                        }
                        else
                        {
                            x1_gl_w  = phi1->xg;
                            w1_gl_w  = phi1->wg;
                            dx1_gl_w = phi1->dxg;
                            dw1_gl_w = phi1->dwg;
                            for (size_t jj = 0; jj < ny; jj++)
                            {
                                fastgl::QuadPair gl_y_w = fastgl::GLPair(ny, jj+1);
                                x2_gl_w(jj) =-gl_y_w.x();
                                w2_gl_w(jj) = gl_y_w.weight;
                            }
                        }
                        arma::vec x1_gauss = Chebyshev::gaussLobatto(nx);
                        arma::vec x2_gauss = Chebyshev::gaussLobatto(ny);
                        arma::mat T1_gauss = Lagrange::interpolationMatrix(x1_gauss, x1_gl_w);
                        arma::mat T2_gauss = Lagrange::interpolationMatrix(x2_gauss, x2_gl_w);
                        if (c == 0) // South
                        {
                            arma::mat dT1_gauss = Lagrange::interpolationMatrix(x1_gauss, dx1_gl_w);
                            arma::vec xw_0 =  T1_gauss * x.col(0);
                            arma::vec yw_0 =  T1_gauss * y.col(0);
                            arma::vec xw_1 = dT1_gauss * x.col(0);
                            arma::vec yw_1 = dT1_gauss * y.col(0);
                            arma::mat T1_w  (nx, nx, arma::fill::none);
                            arma::mat T1_1_w(nx, nx, arma::fill::none);
                            arma::mat dT1_w (nx, nx, arma::fill::none);
                            T1_w.col(0)   = phi1->constant(nx);
                            T1_1_w.col(0) = phi1->constant(nx);
                            dT1_w.col(0)  = phi1->constantDerivative(nx);
                            T1_w.col(1)   = phi1->linear(x1_gl_w);
                            T1_1_w.col(1) = phi1->linear(dx1_gl_w);
                            dT1_w.col(1)  = phi1->linearDerivative(nx);
                            for (size_t p = 1; p < nx-1; p++)
                            {
                                phi1->next(p,  x1_gl_w, T1_w);
                                phi1->next(p, dx1_gl_w, T1_1_w);
                                phi1->nextDerivative(p, x1_gl_w, T1_w, dT1_w);
                            }
                            arma::vec cw1 = phi1->weightFunctionDerivativeFactor(dx1_gl_w);
                            double w2_w = phi2->weightFunction(-1);
                            for (size_t ii = 0; ii < nx; ii++)
                                for (size_t jj = 0; jj < ny; jj++)
                                {
                                    double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                    double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                    for (size_t q = 0; q < ny; q++)
                                    {
                                        double t2_w = phi2->left(q);
                                        double psi2_w = w2_w*t2_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_1 = pow(norm(r_1), 3);
                                                double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x2_gl_w(jj), 2);
                                                double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 + x2_gl_w(jj), 2);
                                                for (size_t p = 0; p < nx; p++)
                                                    A(k, p+q*nx) += (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1(ii)) * psi2_w; 
                                            }
                                    }
                                }
                            if (sym == Symmetry::y)
                            {
                                yw_0 *=-1;
                                yw_1 *=-1;
                                for (size_t ii = 0; ii < nx; ii++)
                                    for (size_t jj = 0; jj < ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        for (size_t q = 0; q < ny; q++)
                                        {
                                            double t2_w = phi2->left(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                    arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x2_gl_w(jj), 2);
                                                    double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 + x2_gl_w(jj), 2);
                                                    for (size_t p = 0; p < nx; p++)
                                                        A(k, p+q*nx) -= (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1(ii)) * psi2_w; 
                                                }
                                        }
                                    }
                            }
                        }
                        else if (c == 1) // East
                        {
                            arma::mat dT2_gauss = Lagrange::interpolationMatrix(x2_gauss, dx2_gl_w);
                            arma::vec xw_0 =  T2_gauss * x.row(nx-1).t();
                            arma::vec yw_0 =  T2_gauss * y.row(nx-1).t();
                            arma::vec xw_2 = dT2_gauss * x.row(nx-1).t();
                            arma::vec yw_2 = dT2_gauss * y.row(nx-1).t();
                            double w1_w = phi1->weightFunction(1);
                            arma::mat  T2_w  (ny, ny, arma::fill::none);
                            arma::mat  T2_2_w(ny, ny, arma::fill::none);
                            arma::mat dT2_w  (ny, ny, arma::fill::none);
                            T2_w.col(0)   = phi2->constant(ny);
                            T2_2_w.col(0) = phi2->constant(ny);
                            dT2_w.col(0)  = phi2->constantDerivative(ny);
                            T2_w.col(1)   = phi2->linear(x2_gl_w);
                            T2_2_w.col(1) = phi2->linear(dx2_gl_w);
                            dT2_w.col(1)  = phi2->linearDerivative(ny);
                            for (size_t q = 1; q < ny-1; q++)
                            {
                                phi2->next(q,  x2_gl_w, T2_w);
                                phi2->next(q, dx2_gl_w, T2_2_w);
                                phi2->nextDerivative(q, x2_gl_w, T2_w, dT2_w);
                            }
                            arma::vec cw2 = phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                            for (size_t jj = 0; jj < ny; jj++)
                                for (size_t ii = 0; ii < nx; ii++)
                                {
                                    double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                    double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                    for (size_t p = 0; p < nx; p++)
                                    {
                                        double t1_w = phi1->right(p);
                                        double psi1_w = w1_w*t1_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_2 = pow(norm(r_2), 3);
                                                double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x1_gl_w(ii), 2);
                                                double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 - x1_gl_w(ii), 2);
                                                for (size_t q = 0; q < ny; q++)
                                                    A(k, p+q*nx) += psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2(jj));
                                            }
                                    }
                                }
                            if (sym == Symmetry::y)
                            {
                                yw_0 *=-1;
                                yw_2 *=-1;
                                for (size_t jj = 0; jj < ny; jj++)
                                    for (size_t ii = 0; ii < nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        for (size_t p = 0; p < nx; p++)
                                        {
                                            double t1_w = phi1->right(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                    arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x1_gl_w(ii), 2);
                                                    double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 - x1_gl_w(ii), 2);
                                                    for (size_t q = 0; q < ny; q++)
                                                        A(k, p+q*nx) -= psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2(jj));
                                                }
                                            }
                                    }
                            }
                        }
                        else if (c == 2) // North
                        {
                            arma::mat dT1_gauss = Lagrange::interpolationMatrix(x1_gauss, dx1_gl_w);
                            arma::vec xw_0 =  T1_gauss * x.col(ny-1);
                            arma::vec yw_0 =  T1_gauss * y.col(ny-1);
                            arma::vec xw_1 = dT1_gauss * x.col(ny-1);
                            arma::vec yw_1 = dT1_gauss * y.col(ny-1);
                            arma::mat  T1_w  (nx, nx, arma::fill::none);
                            arma::mat  T1_1_w(nx, nx, arma::fill::none);
                            arma::mat dT1_w  (nx, nx, arma::fill::none);
                            T1_w.col(0)   = phi1->constant(nx);
                            T1_1_w.col(0) = phi1->constant(nx);
                            dT1_w.col(0)  = phi1->constantDerivative(nx);
                            T1_w.col(1)   = phi1->linear(x1_gl_w);
                            T1_1_w.col(1) = phi1->linear(dx1_gl_w);
                            dT1_w.col(1)  = phi1->linearDerivative(nx);
                            for (size_t p = 1; p < nx-1; p++)
                            {
                                phi1->next(p,  x1_gl_w, T1_w);
                                phi1->next(p, dx1_gl_w, T1_1_w);
                                phi1->nextDerivative(p, x1_gl_w, T1_w, dT1_w);
                            }
                            arma::vec cw1 = phi1->weightFunctionDerivativeFactor(dx1_gl_w);
                            double w2_w = phi2->weightFunction(1);
                            for (size_t ii = 0; ii < nx; ii++)
                                for (size_t jj = 0; jj < ny; jj++)
                                {
                                    double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                    double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                    for (size_t q = 0; q < ny; q++)
                                    {
                                        double t2_w = phi2->right(q);
                                        double psi2_w = w2_w*t2_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_1 = pow(norm(r_1), 3);
                                                double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x2_gl_w(jj), 2);
                                                double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 - x2_gl_w(jj), 2);
                                                for (size_t p = 0; p < nx; p++)
                                                    A(k, p+q*nx) -= (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1(ii))*psi2_w;
                                            }
                                    }
                                }
                            if (sym == Symmetry::y)
                            {
                                yw_0 *=-1;
                                yw_1 *=-1;
                                for (size_t ii = 0; ii < nx; ii++)
                                    for (size_t jj = 0; jj < ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        for (size_t q = 0; q < ny; q++)
                                        {
                                            double t2_w = phi2->right(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j)};
                                                    arma::vec::fixed<2> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    double c1_0 =  w1_gl_w(ii)*w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 - x2_gl_w(jj), 2);
                                                    double c1_1 = dw1_gl_w(ii)*w2_gl_w(jj)/r3_1 * r_1(1)/pow(1 - x2_gl_w(jj), 2);
                                                    for (size_t p = 0; p < nx; p++)
                                                        A(k, p+q*nx) += (c1_0*dT1_w(ii, p) + c1_1*T1_1_w(ii, p)*cw1(ii))*psi2_w;
                                                }
                                        }
                                    }
                            }
                        }
                        else // West
                        {
                            arma::mat dT2_gauss = Lagrange::interpolationMatrix(x2_gauss, dx2_gl_w);
                            arma::vec xw_0 =  T2_gauss * x.row(0).t();
                            arma::vec yw_0 =  T2_gauss * y.row(0).t();
                            arma::vec xw_2 = dT2_gauss * x.row(0).t();
                            arma::vec yw_2 = dT2_gauss * y.row(0).t();
                            double w1_w = phi1->weightFunction(-1);
                            arma::mat  T2_w  (ny, ny, arma::fill::none);
                            arma::mat  T2_2_w(ny, ny, arma::fill::none);
                            arma::mat dT2_w  (ny, ny, arma::fill::none);
                            T2_w.col(0)   = phi2->constant(ny);
                            T2_2_w.col(0) = phi2->constant(ny);
                            dT2_w.col(0)  = phi2->constantDerivative(ny);
                            T2_w.col(1)   = phi2->linear(x2_gl_w);
                            T2_2_w.col(1) = phi2->linear(dx2_gl_w);
                            dT2_w.col(1)  = phi2->linearDerivative(ny);
                            for (size_t q = 1; q < ny-1; q++)
                            {
                                phi2->next(q,  x2_gl_w, T2_w);
                                phi2->next(q, dx2_gl_w, T2_2_w);
                                phi2->nextDerivative(q, x2_gl_w, T2_w, dT2_w);
                            }
                            arma::vec cw2 = phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                            for (size_t jj = 0; jj < ny; jj++)
                                for (size_t ii = 0; ii < nx; ii++)
                                {
                                    double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                    double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                    for (size_t p = 0; p < nx; p++)
                                    {
                                        double t1_w = phi1->left(p);
                                        double psi1_w = w1_w*t1_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_2 = pow(norm(r_2), 3);
                                                double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x1_gl_w(ii), 2);
                                                double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 + x1_gl_w(ii), 2);
                                                for (size_t q = 0; q < ny; q++)
                                                    A(k, p+q*nx) -= psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2(jj));
                                            }
                                    }
                            }
                            if (sym == Symmetry::y)
                            {
                                yw_0 *=-1;
                                yw_2 *=-1;
                                for (size_t jj = 0; jj < ny; jj++)
                                    for (size_t ii = 0; ii < nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        for (size_t p = 0; p < nx; p++)
                                        {
                                            double t1_w = phi1->left(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<2> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j)};
                                                    arma::vec::fixed<2> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    double c2_0 = w1_gl_w(ii)* w2_gl_w(jj)/r3_0 * r_0(1)/pow(1 + x1_gl_w(ii), 2);
                                                    double c2_2 = w1_gl_w(ii)*dw2_gl_w(jj)/r3_2 * r_2(1)/pow(1 + x1_gl_w(ii), 2);
                                                    for (size_t q = 0; q < ny; q++)
                                                        A(k, p+q*nx) += psi1_w*(c2_0*dT2_w(jj, q) + c2_2*T2_2_w(jj, q)*cw2(jj));
                                                }
                                        }
                                    }
                            }
                        }
                    }
            if (sym == Symmetry::y)
            {
                arma::vec  x1_gl = phi1->xg;
                arma::vec  w1_gl = phi1->wg;
                arma::vec dx1_gl = phi1->dxg;
                arma::vec dw1_gl = phi1->dwg;
                arma::vec  x2_gl = phi2->xg;
                arma::vec  w2_gl = phi2->wg;
                arma::vec dx2_gl = phi2->dxg;
                arma::vec dw2_gl = phi2->dwg;
                auto [x_0_gl, y_0_gl] = Lagrange::TransfiniteQuadMap( x1_gl,  x2_gl, chi);
                auto [x_1_gl, y_1_gl] = Lagrange::TransfiniteQuadMap(dx1_gl,  x2_gl, chi);
                auto [x_2_gl, y_2_gl] = Lagrange::TransfiniteQuadMap( x1_gl, dx2_gl, chi);
                auto [dx_0_gldx1, dx_0_gldx2, dy_0_gldx1, dy_0_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl,  x2_gl, chi);
                auto [dx_1_gldx1, dx_1_gldx2, dy_1_gldx1, dy_1_gldx2] = Lagrange::TransfiniteQuadMetrics(dx1_gl,  x2_gl, chi);
                auto [dx_2_gldx1, dx_2_gldx2, dy_2_gldx1, dy_2_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl, dx2_gl, chi);
                y_0_gl     =-y_0_gl;
                y_1_gl     =-y_1_gl;
                y_2_gl     =-y_2_gl;
                dy_0_gldx1 =-dy_0_gldx1;
                dy_1_gldx1 =-dy_1_gldx1;
                dy_2_gldx1 =-dy_2_gldx1;
                dy_0_gldx2 =-dy_0_gldx2;
                dy_1_gldx2 =-dy_1_gldx2;
                dy_2_gldx2 =-dy_2_gldx2;
                arma::vec cw1 = phi1->weightFunctionDerivativeFactor(dx1_gl);
                arma::vec cw2 = phi2->weightFunctionDerivativeFactor(dx2_gl);
                arma::mat T1  (nx, nx, arma::fill::none);
                arma::mat T1_1(nx, nx, arma::fill::none);
                arma::mat dT1 (nx, nx, arma::fill::none);
                T1.col(0)   = phi1->constant(nx);
                T1_1.col(0) = phi1->constant(nx);
                dT1.col(0)  = phi1->constantDerivative(nx);
                T1.col(1)   = phi1->linear(x1_gl);
                T1_1.col(1) = phi1->linear(dx1_gl);
                dT1.col(1)  = phi1->linearDerivative(nx);
                for (size_t p = 1; p < nx-1; p++)
                {
                    phi1->next(p,  x1_gl, T1);
                    phi1->next(p, dx1_gl, T1_1);
                    phi1->nextDerivative(p, x1_gl, T1, dT1);
                }
                arma::mat T2  (ny, ny, arma::fill::none);
                arma::mat T2_2(ny, ny, arma::fill::none);
                arma::mat dT2 (ny, ny, arma::fill::none);
                T2.col(0)   = phi2->constant(ny);
                T2_2.col(0) = phi2->constant(ny);
                dT2.col(0)  = phi2->constantDerivative(ny);
                T2.col(1)   = phi2->linear(x2_gl);
                T2_2.col(1) = phi2->linear(dx2_gl);
                dT2.col(1)  = phi2->linearDerivative(ny);
                for (size_t q = 1; q < ny-1; q++)
                {
                    phi2->next(q,  x2_gl, T2);
                    phi2->next(q, dx2_gl, T2_2);
                    phi2->nextDerivative(q, x2_gl, T2, dT2);
                }
                #pragma omp parallel for default(shared)
                for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction
                    for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction
                        for (size_t jj = 0; jj < ny; jj++)
                            for (size_t ii = 0; ii < nx; ii++)
                            {
                                arma::vec::fixed<2> r_0 = {x_0_gl(ii, jj) - xC(i, j), y_0_gl(ii, jj) - yC(i, j)};
                                arma::vec::fixed<2> r_1 = {x_1_gl(ii, jj) - xC(i, j), y_1_gl(ii, jj) - yC(i, j)};
                                arma::vec::fixed<2> r_2 = {x_2_gl(ii, jj) - xC(i, j), y_2_gl(ii, jj) - yC(i, j)};
                                double r3_0 = pow(norm(r_0), 3);
                                double r3_1 = pow(norm(r_1), 3);
                                double r3_2 = pow(norm(r_2), 3);
                                double c1_0 =  w1_gl(ii)* w2_gl(jj)/r3_0 * (r_0(0)*dy_0_gldx2(ii, jj) - r_0(1)*dx_0_gldx2(ii, jj));
                                double c2_0 =  w1_gl(ii)* w2_gl(jj)/r3_0 * (r_0(0)*dy_0_gldx1(ii, jj) - r_0(1)*dx_0_gldx1(ii, jj));
                                double c1_1 = dw1_gl(ii)* w2_gl(jj)/r3_1 * (r_1(0)*dy_1_gldx2(ii, jj) - r_1(1)*dx_1_gldx2(ii, jj));
                                double c2_2 =  w1_gl(ii)*dw2_gl(jj)/r3_2 * (r_2(0)*dy_2_gldx1(ii, jj) - r_2(1)*dx_2_gldx1(ii, jj));
                                for (size_t q = 0; q < ny; q++) // Loop over Polynomial 2-direction
                                    for (size_t p = 0; p < nx; p++) // Loop over Polynomial 1-direction
                                    {
                                        double dmu0dx1 = dT1(ii, p) *  T2(jj, q);
                                        double dmu0dx2 =  T1(ii, p) * dT2(jj, q);
                                        double dmu1dx1 = T1_1(ii, p) * T2(jj, q) * cw1(ii);
                                        double dmu2dx2 = T1(ii, p) * T2_2(jj, q) * cw2(jj);

                                        A(i+j*nx, p+q*nx) -= c1_0*dmu0dx1 - c2_0*dmu0dx2 + c1_1*dmu1dx1 - c2_2*dmu2dx2;
                                    }
                            }
            }
            break;
        }
        case Analysis::nonlinear:
        {
            arma::mat dzdxi_1 = D1*zC;
            arma::mat dzdxi_2 = zC*D2.t();
            arma::mat d2zdxi_12 = D1*dzdxi_1;
            arma::mat d2zdxi_1dxi_2 = D1*dzdxi_2;
            arma::mat d2zdxi_22 = dzdxi_2*D2.t();

            #pragma omp parallel for
            for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction
                for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction
                {
                    arma::vec::fixed<3> dXdxi_1       = {J11(i, j), J21(i, j), dzdxi_1(i, j)};
                    arma::vec::fixed<3> dXdxi_2       = {J12(i, j), J22(i, j), dzdxi_2(i, j)};
                    arma::vec::fixed<3> d2Xdxi_12     = {dJ11dxi_1(i, j), dJ21dxi_1(i, j), d2zdxi_12(i, j)};
                    arma::vec::fixed<3> d2Xdxi_1dxi_2 = {dJ11dxi_2(i, j), dJ22dxi_1(i, j), d2zdxi_1dxi_2(i, j)};
                    arma::vec::fixed<3> d2Xdxi_22     = {dJ12dxi_2(i, j), dJ22dxi_2(i, j), d2zdxi_22(i, j)};
                    
                    auto [theta, rho_tilde, weight] = externalContour(x_left(i), x_right(i), y_lower(j), y_upper(j), xi_1(i), xi_2(j));
                    arma::cube cT(n_theta, 4, std::max({nx, ny, phi1->m, phi2->m})+1, arma::fill::none);
                    arma::cube sT(n_theta, 4, std::max({nx, ny, phi1->m, phi2->m})+1, arma::fill::none);
                    cT.slice(0).fill(1);
                    sT.slice(0).fill(1);
                    cT.slice(1) = cos(theta);
                    sT.slice(1) = sin(theta);
                    for (size_t ii = 2; ii < cT.n_slices; ii++)
                    {
                        cT.slice(ii) = cT.slice(ii-1)%cT.slice(1);
                        sT.slice(ii) = sT.slice(ii-1)%sT.slice(1);
                    }
                    size_t k = i+j*nx;
                    for (size_t q = 0; q < ny; q++) // Loop over Polynomial 2-direction
                        for (size_t p = 0; p < nx; p++) // Loop over Polynomial 1-direction
                            for (size_t quarter = 0; quarter < 4; quarter++)
                            {
                                arma::mat dmudxi_1(n_theta, p+q+phi1->m+phi2->m+1), dmudxi_2(n_theta, p+q+phi1->m+phi2->m+1);
                                arma::mat F1(n_theta, p+1, arma::fill::none), F3(n_theta, p, arma::fill::none);
                                arma::mat F2(n_theta, q+1, arma::fill::none), F4(n_theta, q, arma::fill::none);
                                arma::mat Fc1(n_theta, phi1->m+1, arma::fill::none), Fc2(n_theta, phi2->m+1, arma::fill::none);
                                arma::mat Fd1(n_theta, phi1->m+1, arma::fill::none), Fd2(n_theta, phi2->m+1, arma::fill::none);
                                for (size_t s = 0; s < p; s++)
                                {
                                    F1.col(s) =  f1(p)(i, s) * cT.slice(s).col(quarter);
                                    F3.col(s) = df1(p)(i, s) * cT.slice(s).col(quarter);
                                }
                                F1.col(p) = f1(p)(i, p) * cT.slice(p).col(quarter);
                                for (size_t t = 0; t < q; t++)
                                {
                                    F2.col(t) =  f2(q)(j, t) * sT.slice(t).col(quarter);
                                    F4.col(t) = df2(q)(j, t) * sT.slice(t).col(quarter);
                                }
                                F2.col(q) = f2(q)(j, q) * sT.slice(q).col(quarter);
                                for (size_t k1 = 0; k1 <= phi1->m; k1++)
                                {
                                    Fc1.col(k1) = c1(i, k1) * cT.slice(k1).col(quarter);
                                    Fd1.col(k1) = d1(i, k1) * cT.slice(k1).col(quarter);
                                }
                                for (size_t k2 = 0; k2 <= phi2->m; k2++)
                                {
                                    Fc2.col(k2) = c2(j, k2) * sT.slice(k2).col(quarter);
                                    Fd2.col(k2) = d2(j, k2) * sT.slice(k2).col(quarter);
                                }
                                for (size_t s = 0; s <= p; s++)
                                    for (size_t t = 0; t <= q; t++)
                                    {
                                        arma::vec F12 = F1.col(s) % F2.col(t);
                                        for (size_t k2 = 0; k2 <= phi2->m; k2++)
                                        {
                                            arma::vec Fc12 = Fc2.col(k2) % F12;
                                            arma::vec Fd12 = Fd2.col(k2) % F12;
                                            for (size_t k1 = 0; k1 <= phi1->m; k1++)
                                            {
                                                dmudxi_1.col(s+t+k1+k2) += Fd1.col(k1) % Fc12;
                                                dmudxi_2.col(s+t+k1+k2) += Fc1.col(k1) % Fd12;
                                            }
                                        }
                                    }

                                if (p > 0 || q > 0)
                                    for (size_t k2 = 0; k2 <= phi2->m; k2++)
                                        for (size_t k1 = 0; k1 <= phi1->m; k1++)
                                        {
                                            arma::vec F12 = Fc1.col(k1) % Fc2.col(k2);
                                            for (size_t s = 0; s < p; s++)
                                            {
                                                arma::vec F123 = F3.col(s) % F12;
                                                for (size_t t = 0; t <= q; t++)
                                                    dmudxi_1.col(s+t+k1+k2) += F2.col(t) % F123;
                                            }
                                            for (size_t t = 0; t < q; t++)
                                            {
                                                arma::vec F124 = F4.col(t) % F12;
                                                for (size_t s = 0; s <= p; s++)
                                                    dmudxi_2.col(s+t+k1+k2) += F1.col(s) % F124;
                                            }
                                        }
                                arma::mat dmudx = (J22(i, j)*nC(k, 2) - nC(k, 1)*dzdxi_2(i, j))*dmudxi_1
                                                - (J21(i, j)*nC(k, 2) - nC(k, 1)*dzdxi_1(i, j))*dmudxi_2;
                                arma::mat dmudy = (J11(i, j)*nC(k, 2) - nC(k, 0)*dzdxi_1(i, j))*dmudxi_2
                                                - (J12(i, j)*nC(k, 2) - nC(k, 0)*dzdxi_2(i, j))*dmudxi_1;
                                arma::mat dmudz = (J12(i, j)*nC(k, 1) - nC(k, 0)*J22(i, j))*dmudxi_1
                                                - (J11(i, j)*nC(k, 1) - nC(k, 0)*J21(i, j))*dmudxi_2;
                                arma::vec::fixed<3> q_mu;
                                for (size_t n = 0; n < n_theta; n++)
                                {
                                    arma::vec::fixed<3> A_t = dXdxi_1*cT(n, quarter, 1) + dXdxi_2*sT(n, quarter, 1);
                                    arma::vec::fixed<3> B_t = d2Xdxi_12*cT(n, quarter, 2)/2 + d2Xdxi_1dxi_2*cT(n, quarter, 1)*sT(n, quarter, 1) + d2Xdxi_22*sT(n, quarter, 2)/2;
                                    double C_t  = dot(A_t, B_t);
                                    double A_abs = norm(A_t);
                                    double A3 = pow(A_abs, 3);
                                    double A5 = pow(A_abs, 5);
                                    arma::vec::fixed<3> C1 = A_t/A3;
                                    arma::vec::fixed<3> C2 = B_t/A3 - 3*A_t*C_t/A5;
                                    arma::vec::fixed<3> C3 =-3*B_t*C_t/A5;
                                    arma::vec::fixed<3> gamma_0 = {dmudy(n, 0)*nC(k, 2) - dmudz(n, 0)*nC(k, 1),
                                                                   dmudz(n, 0)*nC(k, 0) - dmudx(n, 0)*nC(k, 2),
                                                                   dmudx(n, 0)*nC(k, 1) - dmudy(n, 0)*nC(k, 0)};
                                    arma::vec::fixed<3> F_1 = cross(gamma_0, C1);
                                    arma::vec::fixed<3> F_2 = cross(gamma_0, C2);
                                    arma::vec::fixed<3> F_3 = cross(gamma_0, C3);
                                    q_mu += weight(n, quarter)*F_1*log(rho_tilde(n, quarter)*A_abs);
                                    q_mu += weight(n, quarter)*F_2*rho_tilde(n, quarter);
                                    q_mu += weight(n, quarter)*F_3*pow(rho_tilde(n, quarter), 2)/2;
                                    for (size_t ii = 1; ii < dmudxi_1.n_cols; ii++)
                                    {
                                        gamma_0 = {dmudy(n, ii)*nC(k, 2) - dmudz(n, ii)*nC(k, 1),
                                                   dmudz(n, ii)*nC(k, 0) - dmudx(n, ii)*nC(k, 2),
                                                   dmudx(n, ii)*nC(k, 1) - dmudy(n, ii)*nC(k, 0)};
                                        F_1 = cross(gamma_0, C1);
                                        F_2 = cross(gamma_0, C2);
                                        F_3 = cross(gamma_0, C3);
                                        q_mu += weight(n, quarter)*F_1*pow(rho_tilde(n, quarter), ii)/ii;
                                        q_mu += weight(n, quarter)*F_2*pow(rho_tilde(n, quarter), ii+1)/(ii+1);
                                        q_mu += weight(n, quarter)*F_3*pow(rho_tilde(n, quarter), ii+2)/(ii+2);
                                    }
                                }
                                A(k, p+q*nx) += dot(q_mu, nC.row(k));
                            }
                    size_t c = 1;
                    if (x_left(i) == -1. && x_right(i) < 1. && y_lower(j) == -1. && y_upper(j) == 1.)
                        integralRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*ny, x_right(i));
                    else if (x_left(i)  > -1. && x_right(i) == 1. && y_lower(j) == -1. && y_upper(j) == 1.)
                        integralLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*ny, x_left(i));
                    else if (x_left(i) == -1. && x_right(i) == 1. && y_lower(j) == -1. &&  y_upper(j) < 1.)
                        integralUpper(i, j, c*nx, c*std::ceil((1-y_upper(j))/2*ny), y_upper(j));
                    else if (x_left(i) == -1. && x_right(i) == 1. && y_lower(j) >  -1. && y_upper(j) == 1.)
                        integralLower(i, j, c*nx, c*std::ceil((y_lower(j)+1)/2*ny), y_lower(j));
                    else if (x_left(i) == -1. && y_lower(j) == -1.)
                    {
                        integralUpper(i, j, c*nx, c*std::ceil((1-y_upper(j))/2*ny), y_upper(j));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                    else if (x_left(i) == -1. && y_upper(j) == 1.)
                    {
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*ny, x_right(i));
                    }
                    else if (x_right(i) == 1. && y_lower(j) == -1.)
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*ny, x_left(i));
                    }
                    else if (x_right(i) == 1. && y_upper(j) == 1.)
                    {
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLower(i, j, c*nx, c*std::ceil((y_lower(j)+1)/2*ny), y_lower(j));
                    }
                    else if (x_left(i) == -1.)
                    {
                        integralUpper(i, j, c*nx, c*std::ceil((1-y_upper(j))/2*ny), y_upper(j));
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                    else if (x_right(i) == 1.)
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLower(i, j, c*nx, c*std::ceil((y_lower(j)+1)/2*ny), y_lower(j));
                    }
                    else if (y_lower(j) == -1.)
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*ny, x_left(i));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                    else if (y_upper(j) == 1.)
                    {
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*ny, x_right(i));
                    }
                    else
                    {
                        integralUpperRight(i, j, c*std::ceil((1-x_left(i)) /2*nx), c*std::ceil((1-y_upper(j))/2*ny), x_left(i),  y_upper(j));
                        integralUpperLeft(i, j, c*std::ceil((x_left(i)+1) /2*nx), c*std::ceil((1-y_lower(j))/2*ny), x_left(i),  y_lower(j));
                        integralLowerLeft(i, j, c*std::ceil((x_right(i)+1)/2*nx), c*std::ceil((y_lower(j)+1)/2*ny), x_right(i), y_lower(j));
                        integralLowerRight(i, j, c*std::ceil((1-x_right(i))/2*nx), c*std::ceil((y_upper(j)+1)/2*ny), x_right(i), y_upper(j));
                    }
                }
            for (const Wake* w:wakes)
                for (size_t c = 0; c < 4; c++)
                    if (chi[c] == w->chi)
                    {
                        arma::vec x1_gl_w(nx, arma::fill::none), x2_gl_w(ny, arma::fill::none);
                        arma::vec w1_gl_w(nx, arma::fill::none), w2_gl_w(ny, arma::fill::none);
                        arma::vec dx1_gl_w, dw1_gl_w, dx2_gl_w, dw2_gl_w;
                        if (c == 1 || c == 3)
                        {
                            for (size_t ii = 0; ii < nx; ii++)
                            {
                                fastgl::QuadPair gl_x_w = fastgl::GLPair(nx, ii+1);
                                x1_gl_w(ii) =-gl_x_w.x();
                                w1_gl_w(ii) = gl_x_w.weight;
                            }
                            x2_gl_w  = phi2->xg;
                            w2_gl_w  = phi2->wg;
                            dx2_gl_w = phi2->dxg;
                            dw2_gl_w = phi2->dwg;
                        }
                        else
                        {
                            x1_gl_w  = phi1->xg;
                            w1_gl_w  = phi1->wg;
                            dx1_gl_w = phi1->dxg;
                            dw1_gl_w = phi1->dwg;
                            for (size_t jj = 0; jj < ny; jj++)
                            {
                                fastgl::QuadPair gl_y_w = fastgl::GLPair(ny, jj+1);
                                x2_gl_w(jj) =-gl_y_w.x();
                                w2_gl_w(jj) = gl_y_w.weight;
                            }
                        }
                        arma::vec x1_gauss = Chebyshev::gaussLobatto(nx);
                        arma::vec x2_gauss = Chebyshev::gaussLobatto(ny);
                        arma::mat D1_gauss = Chebyshev::derivativeMatrix(x1_gauss, Derivative::first);
                        arma::mat D2_gauss = Chebyshev::derivativeMatrix(x2_gauss, Derivative::first);
                        arma::mat dxdx1_gauss = D1_gauss * x;
                        arma::mat dydx1_gauss = D1_gauss * y;
                        arma::mat dzdx1_gauss = D1_gauss * z;
                        arma::mat dxdx2_gauss = x * D2_gauss.t();
                        arma::mat dydx2_gauss = y * D2_gauss.t();
                        arma::mat dzdx2_gauss = z * D2_gauss.t();
                        arma::mat T1_gauss = Lagrange::interpolationMatrix(x1_gauss, x1_gl_w);
                        arma::mat T2_gauss = Lagrange::interpolationMatrix(x2_gauss, x2_gl_w);
                        if (c == 0) // South
                        {
                            arma::mat dT1_gauss = Lagrange::interpolationMatrix(x1_gauss, dx1_gl_w);
                            arma::vec xw_0    =  T1_gauss *           x.col(0);
                            arma::vec xw_1    = dT1_gauss *           x.col(0);
                            arma::vec yw_0    =  T1_gauss *           y.col(0);
                            arma::vec yw_1    = dT1_gauss *           y.col(0);
                            arma::vec zw_0    =  T1_gauss *           z.col(0);
                            arma::vec zw_1    = dT1_gauss *           z.col(0);
                            arma::vec dxdx1_0 =  T1_gauss * dxdx1_gauss.col(0);
                            arma::vec dxdx1_1 = dT1_gauss * dxdx1_gauss.col(0);
                            arma::vec dydx1_0 =  T1_gauss * dydx1_gauss.col(0);
                            arma::vec dydx1_1 = dT1_gauss * dydx1_gauss.col(0);
                            arma::vec dzdx1_0 =  T1_gauss * dzdx1_gauss.col(0);
                            arma::vec dzdx1_1 = dT1_gauss * dzdx1_gauss.col(0);
                            arma::mat T1_w  (nx, nx, arma::fill::none);
                            arma::mat T1_1_w(nx, nx, arma::fill::none);
                            arma::mat dT1_w (nx, nx, arma::fill::none);
                            T1_w.col(0)   = phi1->constant(nx);
                            T1_1_w.col(0) = phi1->constant(nx);
                            dT1_w.col(0)  = phi1->constantDerivative(nx);
                            T1_w.col(1)   = phi1->linear(x1_gl_w);
                            T1_1_w.col(1) = phi1->linear(dx1_gl_w);
                            dT1_w.col(1)  = phi1->linearDerivative(nx);
                            for (size_t p = 1; p < nx-1; p++)
                            {
                                phi1->next(p,  x1_gl_w, T1_w);
                                phi1->next(p, dx1_gl_w, T1_1_w);
                                phi1->nextDerivative(p, x1_gl_w, T1_w, dT1_w);
                            }
                            arma::vec cw1 = phi1->weightFunctionDerivativeFactor(dx1_gl_w);
                            double w2_w = phi2->weightFunction(-1);
                            for (size_t ii = 0; ii < nx; ii++)
                            {
                                arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                for (size_t jj = 0; jj < ny; jj++)
                                {
                                    double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                    double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                    double zW_0 = zw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(alpha)/2;
                                    double zW_1 = zw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(alpha)/2;
                                    double dxdx2 =-pow(1 + x2_gl_w(jj),-2);
                                    // dydx2 = 0;
                                    double dzdx2 =-tan(alpha)/pow(1 + x2_gl_w(jj), 2);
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
                                    for (size_t q = 0; q < ny; q++)
                                    {
                                        double t2_w = phi2->left(q);
                                        double psi2_w = w2_w*t2_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_1 = pow(norm(r_1), 3);
                                                for (size_t p = 0; p < nx; p++)
                                                {
                                                    double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                    double dmudxi_1 = T1_1_w(ii, p) * cw1(ii) * psi2_w;
                                                    arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                    arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                    arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                    arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                    arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                    arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                    A(k, p+q*nx) += dot(q0_mu+q1_mu, nC.row(k));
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
                                for (size_t ii = 0; ii < nx; ii++)
                                {
                                    arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                    arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                    for (size_t jj = 0; jj < ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))/2;
                                        double zW_0 = zw_0(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(alpha)/2;
                                        double zW_1 = zw_1(ii) + (1 - x2_gl_w(jj))/(1 + x2_gl_w(jj))*tan(alpha)/2;
                                        double dxdx2 =-pow(1 + x2_gl_w(jj),-2);
                                        // dydx2 = 0;
                                        double dzdx2 =-tan(alpha)/pow(1 + x2_gl_w(jj), 2);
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
                                        for (size_t q = 0; q < ny; q++)
                                        {
                                            double t2_w = phi2->left(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    for (size_t p = 0; p < nx; p++)
                                                    {
                                                        double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                        double dmudxi_1 = T1_1_w(ii, p) * cw1(ii) * psi2_w;
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                        arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                        A(k, p+q*nx) -= dot(q0_mu+q1_mu, nC.row(k));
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
                            arma::vec xw_0    =  T2_gauss *           x.row(nx-1).t();
                            arma::vec xw_2    = dT2_gauss *           x.row(nx-1).t();
                            arma::vec yw_0    =  T2_gauss *           y.row(nx-1).t();
                            arma::vec yw_2    = dT2_gauss *           y.row(nx-1).t();
                            arma::vec zw_0    =  T2_gauss *           z.row(nx-1).t();
                            arma::vec zw_2    = dT2_gauss *           z.row(nx-1).t();
                            arma::vec dxdx2_0 =  T2_gauss * dxdx2_gauss.row(nx-1).t();
                            arma::vec dxdx2_2 = dT2_gauss * dxdx2_gauss.row(nx-1).t();
                            arma::vec dydx2_0 =  T2_gauss * dydx2_gauss.row(nx-1).t();
                            arma::vec dydx2_2 = dT2_gauss * dydx2_gauss.row(nx-1).t();
                            arma::vec dzdx2_0 =  T2_gauss * dzdx2_gauss.row(nx-1).t();
                            arma::vec dzdx2_2 = dT2_gauss * dzdx2_gauss.row(nx-1).t();
                            double w1_w = phi1->weightFunction(1);
                            arma::mat  T2_w  (ny, ny, arma::fill::none);
                            arma::mat  T2_2_w(ny, ny, arma::fill::none);
                            arma::mat dT2_w(ny, ny, arma::fill::none);
                            T2_w.col(0)   = phi2->constant(ny);
                            T2_2_w.col(0) = phi2->constant(ny);
                            dT2_w.col(0)  = phi2->constantDerivative(ny);
                            T2_w.col(1)   = phi2->linear(x2_gl_w);
                            T2_2_w.col(1) = phi2->linear(dx2_gl_w);
                            dT2_w.col(1)  = phi2->linearDerivative(ny);
                            for (size_t q = 1; q < ny-1; q++)
                            {
                                phi2->next(q,  x2_gl_w, T2_w);
                                phi2->next(q, dx2_gl_w, T2_2_w);
                                phi2->nextDerivative(q, x2_gl_w, T2_w, dT2_w);
                            }
                            arma::vec cw2 = phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                            for (size_t jj = 0; jj < ny; jj++)
                            {
                                arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                for (size_t ii = 0; ii < nx; ii++)
                                {
                                    double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                    double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                    double zW_0 = zw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(alpha)/2;
                                    double zW_2 = zw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(alpha)/2;
                                    double dxdx1 = 1/pow(1 - x1_gl_w(ii), 2);
                                    // dydx1 = 0
                                    double dzdx1 = tan(alpha)/pow(1 - x1_gl_w(ii), 2);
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
                                    for (size_t p = 0; p < nx; p++)
                                    {
                                        double t1_w = phi1->right(p);
                                        double psi1_w = w1_w*t1_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_2 = pow(norm(r_2), 3);
                                                for (size_t q = 0; q < ny; q++)
                                                {
                                                    double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                    double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2(jj);
                                                    arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                    arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                    arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                    arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                    arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                    arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                    A(k, p+q*nx) += dot(q0_mu+q2_mu, nC.row(k));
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
                                for (size_t jj = 0; jj < ny; jj++)
                                {
                                    arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                    arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                    for (size_t ii = 0; ii < nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))/2;
                                        double zW_0 = zw_0(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(alpha)/2;
                                        double zW_2 = zw_2(jj) + (1 + x1_gl_w(ii))/(1 - x1_gl_w(ii))*tan(alpha)/2;
                                        double dxdx1 = 1/pow(1 - x1_gl_w(ii), 2);
                                        // dydx1 = 0
                                        double dzdx1 = tan(alpha)/pow(1 - x1_gl_w(ii), 2);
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
                                        for (size_t p = 0; p < nx; p++)
                                        {
                                            double t1_w = phi1->right(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    for (size_t q = 0; q < ny; q++)
                                                    {
                                                        double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                        double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2(jj);
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                        arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                        A(k, p+q*nx) -= dot(q0_mu+q2_mu, nC.row(k));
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
                            arma::vec xw_0    =  T1_gauss *           x.col(ny-1);
                            arma::vec xw_1    = dT1_gauss *           x.col(ny-1);
                            arma::vec yw_0    =  T1_gauss *           y.col(ny-1);
                            arma::vec yw_1    = dT1_gauss *           y.col(ny-1);
                            arma::vec zw_0    =  T1_gauss *           z.col(ny-1);
                            arma::vec zw_1    = dT1_gauss *           z.col(ny-1);
                            arma::vec dxdx1_0 =  T1_gauss * dxdx1_gauss.col(ny-1);
                            arma::vec dxdx1_1 = dT1_gauss * dxdx1_gauss.col(ny-1);
                            arma::vec dydx1_0 =  T1_gauss * dydx1_gauss.col(ny-1);
                            arma::vec dydx1_1 = dT1_gauss * dydx1_gauss.col(ny-1);
                            arma::vec dzdx1_0 =  T1_gauss * dzdx1_gauss.col(ny-1);
                            arma::vec dzdx1_1 = dT1_gauss * dzdx1_gauss.col(ny-1);
                            arma::mat T1_w  (nx, nx, arma::fill::none);
                            arma::mat T1_1_w(nx, nx, arma::fill::none);
                            arma::mat dT1_w (nx, nx, arma::fill::none);
                            T1_w.col(0)   = phi1->constant(nx);
                            T1_1_w.col(0) = phi1->constant(nx);
                            dT1_w.col(0)  = phi1->constantDerivative(nx);
                            T1_w.col(1)   = phi1->linear(x1_gl_w);
                            T1_1_w.col(1) = phi1->linear(dx1_gl_w);
                            dT1_w.col(1)  = phi1->linearDerivative(nx);
                            for (size_t p = 1; p < nx-1; p++)
                            {
                                phi1->next(p,  x1_gl_w, T1_w);
                                phi1->next(p, dx1_gl_w, T1_1_w);
                                phi1->nextDerivative(p, x1_gl_w, T1_w, dT1_w);
                            }
                            arma::vec cw1 = phi1->weightFunctionDerivativeFactor(dx1_gl_w);
                            double w2_w = phi2->weightFunction(1);
                            for (size_t ii = 0; ii < nx; ii++)
                            {
                                arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                for (size_t jj = 0; jj < ny; jj++)
                                {
                                    double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                    double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                    double zW_0 = zw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(alpha)/2;
                                    double zW_1 = zw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(alpha)/2;
                                    double dxdx2 = 1/pow(1 - x2_gl_w(jj), 2);
                                    // dydx2 = 0
                                    double dzdx2 = tan(alpha)/pow(1 - x2_gl_w(jj), 2);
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
                                    for (size_t q = 0; q < ny; q++)
                                    {
                                        double t2_w = phi2->right(q);
                                        double psi2_w = w2_w*t2_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_1 = pow(norm(r_1), 3);
                                                for (size_t p = 0; p < nx; p++)
                                                {
                                                    double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                    double dmudxi_1 = T1_1_w(ii, p) * cw1(ii) * psi2_w;
                                                    arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                    arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                    arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                    arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                    arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                    arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                    A(k, p+q*nx) += dot(q0_mu+q1_mu, nC.row(k));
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
                                for (size_t ii = 0; ii < nx; ii++)
                                {
                                    arma::vec::fixed<3> e_1_0 = {dxdx1_0(ii), dydx1_0(ii), dzdx1_0(ii)};
                                    arma::vec::fixed<3> e_1_1 = {dxdx1_1(ii), dydx1_1(ii), dzdx1_1(ii)};
                                    for (size_t jj = 0; jj < ny; jj++)
                                    {
                                        double xW_0 = xw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        double xW_1 = xw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))/2;
                                        double zW_0 = zw_0(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(alpha)/2;
                                        double zW_1 = zw_1(ii) + (1 + x2_gl_w(jj))/(1 - x2_gl_w(jj))*tan(alpha)/2;
                                        double dxdx2 = 1/pow(1 - x2_gl_w(jj), 2);
                                        // dydx2 = 0
                                        double dzdx2 = tan(alpha)/pow(1 - x2_gl_w(jj), 2);
                                        arma::vec::fixed<3> e_2 = {dxdx2, 0, dzdx2};
                                        double e_11_0 = dot(e_1_0, e_1_0);
                                        double e_11_1 = dot(e_1_1, e_1_1);
                                        double e_12_0 = dot(e_1_0, e_2);
                                        double e_12_1 = dot(e_1_1, e_2);
                                        double e_22   = dot(e_2, e_2);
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
                                        for (size_t q = 0; q < ny; q++)
                                        {
                                            double t2_w = phi2->right(q);
                                            double psi2_w = w2_w*t2_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(ii) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_1 = {xW_1 - xC(i, j), yw_1(ii) - yC(i, j), zW_1 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_1 = pow(norm(r_1), 3);
                                                    for (size_t p = 0; p < nx; p++)
                                                    {
                                                        double dmudxi_0 =  dT1_w(ii, p) * psi2_w;
                                                        double dmudxi_1 = T1_1_w(ii, p) * cw1(ii) * psi2_w;
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu1 = J1_red*dmudxi_1;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_1 = cross(gradmu1, n1_W);
                                                        arma::vec q0_mu =  w1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q1_mu = dw1_gl_w(ii) * w2_gl_w(jj) * cross(gamma_W_1, r_1)/r3_1;
                                                        A(k, p+q*nx) -= dot(q0_mu+q1_mu, nC.row(k));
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
                            arma::vec xw_0    =  T2_gauss *           x.row(0).t();
                            arma::vec xw_2    = dT2_gauss *           x.row(0).t();
                            arma::vec yw_0    =  T2_gauss *           y.row(0).t();
                            arma::vec yw_2    = dT2_gauss *           y.row(0).t();
                            arma::vec zw_0    =  T2_gauss *           z.row(0).t();
                            arma::vec zw_2    = dT2_gauss *           z.row(0).t();
                            arma::vec dxdx2_0 =  T2_gauss * dxdx2_gauss.row(0).t();
                            arma::vec dxdx2_2 = dT2_gauss * dxdx2_gauss.row(0).t();
                            arma::vec dydx2_0 =  T2_gauss * dydx2_gauss.row(0).t();
                            arma::vec dydx2_2 = dT2_gauss * dydx2_gauss.row(0).t();
                            arma::vec dzdx2_0 =  T2_gauss * dzdx2_gauss.row(0).t();
                            arma::vec dzdx2_2 = dT2_gauss * dzdx2_gauss.row(0).t();
                            double w1_w = phi1->weightFunction(-1);
                            arma::mat  T2_w  (ny, ny, arma::fill::none);
                            arma::mat  T2_2_w(ny, ny, arma::fill::none);
                            arma::mat dT2_w  (ny, ny, arma::fill::none);
                            T2_w.col(0)   = phi2->constant(ny);
                            T2_2_w.col(0) = phi2->constant(ny);
                            dT2_w.col(0)  = phi2->constantDerivative(ny);
                            T2_w.col(1)   = phi2->linear(x2_gl_w);
                            T2_2_w.col(1) = phi2->linear(dx2_gl_w);
                            dT2_w.col(1)  = phi2->linearDerivative(ny);
                            for (size_t q = 1; q < ny-1; q++)
                            {
                                phi2->next(q,  x2_gl_w, T2_w);
                                phi2->next(q, dx2_gl_w, T2_2_w);
                                phi2->nextDerivative(q, x2_gl_w, T2_w, dT2_w);
                            }
                            arma::vec cw2 = phi2->weightFunctionDerivativeFactor(dx2_gl_w);
                            for (size_t jj = 0; jj < ny; jj++)
                            {
                                arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                for (size_t ii = 0; ii < nx; ii++)
                                {
                                    double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                    double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                    double zW_0 = zw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(alpha)/2;
                                    double zW_2 = zw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(alpha)/2;
                                    double dxdx1 =-1/pow(1 + x1_gl_w(ii), 2);
                                    // dydx1 = 0
                                    double dzdx1 =-tan(alpha)/pow(1 + x1_gl_w(ii), 2);
                                    arma::vec::fixed<3> e_1 = {dxdx1, 0, dzdx1};
                                    double e_11   = dot(e_1, e_1);
                                    double e_12_0 = dot(e_1, e_2_0);
                                    double e_12_2 = dot(e_1, e_2_2);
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
                                    for (size_t p = 0; p < nx; p++)
                                    {
                                        double t1_w = phi1->left(p);
                                        double psi1_w = w1_w*t1_w;
                                        for (size_t j = j_min; j < j_max; j++)
                                            for (size_t i = i_min; i < i_max; i++)
                                            {
                                                size_t k = i + j*nx;
                                                arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                double r3_0 = pow(norm(r_0), 3);
                                                double r3_2 = pow(norm(r_2), 3);
                                                for (size_t q = 0; q < ny; q++)
                                                {
                                                    double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                    double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2(jj);
                                                    arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                    arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                    arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                    arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                    arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                    arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                    A(k, p+q*nx) += dot(q0_mu+q2_mu, nC.row(k)); 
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
                                for (size_t jj = 0; jj < ny; jj++)
                                {
                                    arma::vec::fixed<3> e_2_0 = {dxdx2_0(jj), dydx2_0(jj), dzdx2_0(jj)};
                                    arma::vec::fixed<3> e_2_2 = {dxdx2_2(jj), dydx2_2(jj), dzdx2_2(jj)};
                                    for (size_t ii = 0; ii < nx; ii++)
                                    {
                                        double xW_0 = xw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        double xW_2 = xw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))/2;
                                        double zW_0 = zw_0(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(alpha)/2;
                                        double zW_2 = zw_2(jj) + (1 - x1_gl_w(ii))/(1 + x1_gl_w(ii))*tan(alpha)/2;
                                        double dxdx1 =-1/pow(1 + x1_gl_w(ii), 2);
                                        // dydx1 = 0
                                        double dzdx1 =-tan(alpha)/pow(1 + x1_gl_w(ii), 2);
                                        arma::vec::fixed<3> e_1 = {dxdx1, 0, dzdx1};
                                        double e_11 = dot(e_1, e_1);
                                        double e_12_0 = dot(e_1, e_2_0);
                                        double e_12_2 = dot(e_1, e_2_2);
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
                                        for (size_t p = 0; p < nx; p++)
                                        {
                                            double t1_w = phi1->left(p);
                                            double psi1_w = w1_w*t1_w;
                                            for (size_t j = j_min; j < j_max; j++)
                                                for (size_t i = i_min; i < i_max; i++)
                                                {
                                                    size_t k = i + j*nx;
                                                    arma::vec::fixed<3> r_0 = {xW_0 - xC(i, j), yw_0(jj) - yC(i, j), zW_0 - zC(i, j)};
                                                    arma::vec::fixed<3> r_2 = {xW_2 - xC(i, j), yw_2(jj) - yC(i, j), zW_2 - zC(i, j)};
                                                    double r3_0 = pow(norm(r_0), 3);
                                                    double r3_2 = pow(norm(r_2), 3);
                                                    for (size_t q = 0; q < ny; q++)
                                                    {
                                                        double dmudxi_0 = psi1_w * dT2_w(jj, q);
                                                        double dmudxi_2 = psi1_w * T2_2_w(jj, q) * cw2(jj);
                                                        arma::vec::fixed<3> gradmu0 = J0_red*dmudxi_0;
                                                        arma::vec::fixed<3> gradmu2 = J2_red*dmudxi_2;
                                                        arma::vec::fixed<3> gamma_W_0 = cross(gradmu0, n0_W);
                                                        arma::vec::fixed<3> gamma_W_2 = cross(gradmu2, n2_W);
                                                        arma::vec q0_mu = w1_gl_w(ii) *  w2_gl_w(jj) * cross(gamma_W_0, r_0)/r3_0;
                                                        arma::vec q2_mu = w1_gl_w(ii) * dw2_gl_w(jj) * cross(gamma_W_2, r_2)/r3_2;
                                                        A(k, p+q*nx) -= dot(q0_mu+q2_mu, nC.row(k));
                                                    }
                                                }
                                        }
                                    }
                                }
                            }
                        }
                    }
            if (sym == Symmetry::y)
            {
                arma::vec  x1_gl = phi1->xg;
                arma::vec  w1_gl = phi1->wg;
                arma::vec dx1_gl = phi1->dxg;
                arma::vec dw1_gl = phi1->dwg;
                arma::vec  x2_gl = phi2->xg;
                arma::vec  w2_gl = phi2->wg;
                arma::vec dx2_gl = phi2->dxg;
                arma::vec dw2_gl = phi2->dwg;
                arma::mat Tx_gl_0 = Lagrange::interpolationMatrix(x1,  x1_gl);
                arma::mat Ty_gl_0 = Lagrange::interpolationMatrix(x2,  x2_gl);
                arma::mat Tx_gl_1 = Lagrange::interpolationMatrix(x1, dx1_gl);
                arma::mat Ty_gl_2 = Lagrange::interpolationMatrix(x2, dx2_gl);
                arma::mat z_0_gl  = Lagrange::interpolation2D(Tx_gl_0, Ty_gl_0, z,  x1_gl,  x2_gl);
                arma::mat z_1_gl  = Lagrange::interpolation2D(Tx_gl_1, Ty_gl_0, z, dx1_gl,  x2_gl);
                arma::mat z_2_gl  = Lagrange::interpolation2D(Tx_gl_0, Ty_gl_2, z,  x1_gl, dx2_gl);
                arma::mat D1_gl_0 = Lagrange::derivativeMatrix(x1_gl);
                arma::mat D2_gl_0 = Lagrange::derivativeMatrix(x2_gl);
                arma::mat D1_gl_1 = Lagrange::derivativeMatrix(dx1_gl);
                arma::mat D2_gl_2 = Lagrange::derivativeMatrix(dx2_gl);
                arma::mat dz_0_gldx1 = D1_gl_0*z_0_gl;
                arma::mat dz_0_gldx2 = z_0_gl*D2_gl_0.t();
                arma::mat dz_1_gldx1 = D1_gl_1*z_1_gl;
                arma::mat dz_1_gldx2 = z_1_gl*D2_gl_0.t();
                arma::mat dz_2_gldx1 = D1_gl_0*z_2_gl;
                arma::mat dz_2_gldx2 = z_2_gl*D2_gl_2.t();
                auto [x_0_gl, y_0_gl] = Lagrange::TransfiniteQuadMap( x1_gl,  x2_gl, chi);
                auto [x_1_gl, y_1_gl] = Lagrange::TransfiniteQuadMap(dx1_gl,  x2_gl, chi);
                auto [x_2_gl, y_2_gl] = Lagrange::TransfiniteQuadMap( x1_gl, dx2_gl, chi);
                auto [dx_0_gldx1, dx_0_gldx2, dy_0_gldx1, dy_0_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl,  x2_gl, chi);
                auto [dx_1_gldx1, dx_1_gldx2, dy_1_gldx1, dy_1_gldx2] = Lagrange::TransfiniteQuadMetrics(dx1_gl,  x2_gl, chi);
                auto [dx_2_gldx1, dx_2_gldx2, dy_2_gldx1, dy_2_gldx2] = Lagrange::TransfiniteQuadMetrics( x1_gl, dx2_gl, chi);
                y_0_gl     =-y_0_gl;
                y_1_gl     =-y_1_gl;
                y_2_gl     =-y_2_gl;
                dy_0_gldx1 =-dy_0_gldx1;
                dy_1_gldx1 =-dy_1_gldx1;
                dy_2_gldx1 =-dy_2_gldx1;
                dy_0_gldx2 =-dy_0_gldx2;
                dy_1_gldx2 =-dy_1_gldx2;
                dy_2_gldx2 =-dy_2_gldx2;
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
                arma::vec cw1 = phi1->weightFunctionDerivativeFactor(dx1_gl);
                arma::vec cw2 = phi2->weightFunctionDerivativeFactor(dx2_gl);
                arma::mat  T1  (nx, nx, arma::fill::none);
                arma::mat  T1_1(nx, nx, arma::fill::none);
                arma::mat dT1  (nx, nx, arma::fill::none);
                T1.col(0)   = phi1->constant(nx);
                T1_1.col(0) = phi1->constant(nx);
                dT1.col(0)  = phi1->constantDerivative(nx);
                T1.col(1)   = phi1->linear(x1_gl);
                T1_1.col(1) = phi1->linear(dx1_gl);
                dT1.col(1)  = phi1->linearDerivative(nx);
                for (size_t p = 1; p < nx-1; p++)
                {
                    phi1->next(p,  x1_gl, T1);
                    phi1->next(p, dx1_gl, T1_1);
                    phi1->nextDerivative(p, x1_gl, T1, dT1);
                }
                arma::mat  T2  (ny, ny, arma::fill::none);
                arma::mat  T2_2(ny, ny, arma::fill::none);
                arma::mat dT2  (ny, ny, arma::fill::none);
                T2.col(0)   = phi2->constant(ny);
                T2_2.col(0) = phi2->constant(ny);
                dT2.col(0)  = phi2->constantDerivative(ny);
                T2.col(1)   = phi2->linear(x2_gl);
                T2_2.col(1) = phi2->linear(dx2_gl);
                dT2.col(1)  = phi2->linearDerivative(ny);
                for (size_t q = 1; q < ny-1; q++)
                {
                    phi2->next(q,  x2_gl, T2);
                    phi2->next(q, dx2_gl, T2_2);
                    phi2->nextDerivative(q, x2_gl, T2, dT2);
                }
                #pragma omp parallel for default(shared)
                for (size_t j = j_min; j < j_max; j++) // Loop over Collocation Points in 2-direction
                    for (size_t i = i_min; i < i_max; i++) // Loop over Collocation Points in 1-direction
                        for (size_t ii = 0; ii < nx; ii++)
                            for (size_t jj = 0; jj < ny; jj++)
                            {
                                arma::vec::fixed<3> r_0 = {x_0_gl(ii, jj) - xC(i, j), y_0_gl(ii, jj) - yC(i, j), z_0_gl(ii, jj) - zC(i, j)};
                                arma::vec::fixed<3> r_1 = {x_1_gl(ii, jj) - xC(i, j), y_1_gl(ii, jj) - yC(i, j), z_1_gl(ii, jj) - zC(i, j)};
                                arma::vec::fixed<3> r_2 = {x_2_gl(ii, jj) - xC(i, j), y_2_gl(ii, jj) - yC(i, j), z_2_gl(ii, jj) - zC(i, j)};
                                double r3_0 = pow(norm(r_0), 3);
                                double r3_1 = pow(norm(r_1), 3);
                                double r3_2 = pow(norm(r_2), 3);
                                arma::vec::fixed<3> n0_gl = arma::vec::fixed<3>({dy_0_gldx1(ii, jj)*dz_0_gldx2(ii, jj)-dz_0_gldx1(ii, jj)*dy_0_gldx2(ii, jj),
                                                                                 dz_0_gldx1(ii, jj)*dx_0_gldx2(ii, jj)-dx_0_gldx1(ii, jj)*dz_0_gldx2(ii, jj),
                                                                                 dx_0_gldx1(ii, jj)*dy_0_gldx2(ii, jj)-dy_0_gldx1(ii, jj)*dx_0_gldx2(ii, jj)})/sqrt_a0(ii, jj);
                                arma::vec::fixed<3> n1_gl = arma::vec::fixed<3>({dy_1_gldx1(ii, jj)*dz_1_gldx2(ii, jj)-dz_1_gldx1(ii, jj)*dy_1_gldx2(ii, jj),
                                                                                 dz_1_gldx1(ii, jj)*dx_1_gldx2(ii, jj)-dx_1_gldx1(ii, jj)*dz_1_gldx2(ii, jj),
                                                                                 dx_1_gldx1(ii, jj)*dy_1_gldx2(ii, jj)-dy_1_gldx1(ii, jj)*dx_1_gldx2(ii, jj)})/sqrt_a1(ii, jj);
                                arma::vec::fixed<3> n2_gl = arma::vec::fixed<3>({dy_2_gldx1(ii, jj)*dz_2_gldx2(ii, jj)-dz_2_gldx1(ii, jj)*dy_2_gldx2(ii, jj),
                                                                                 dz_2_gldx1(ii, jj)*dx_2_gldx2(ii, jj)-dx_2_gldx1(ii, jj)*dz_2_gldx2(ii, jj),
                                                                                 dx_2_gldx1(ii, jj)*dy_2_gldx2(ii, jj)-dy_2_gldx1(ii, jj)*dx_2_gldx2(ii, jj)})/sqrt_a2(ii, jj);
                                arma::mat::fixed<3, 2> J0_red = {{dy_0_gldx2(ii, jj)*n0_gl(2) - n0_gl(1)*dz_0_gldx2(ii, jj),n0_gl(1)*dz_0_gldx1(ii, jj) - dy_0_gldx1(ii, jj)*n0_gl(2)},
                                                                 {dz_0_gldx2(ii, jj)*n0_gl(0) - n0_gl(2)*dx_0_gldx2(ii, jj),n0_gl(2)*dx_0_gldx1(ii, jj) - dz_0_gldx1(ii, jj)*n0_gl(0)},
                                                                 {dx_0_gldx2(ii, jj)*n0_gl(1) - n0_gl(0)*dy_0_gldx2(ii, jj),n0_gl(0)*dy_0_gldx1(ii, jj) - dx_0_gldx1(ii, jj)*n0_gl(1)}};
                                arma::vec::fixed<3> J1_red = {dy_1_gldx2(ii, jj)*n1_gl(2) - n1_gl(1)*dz_1_gldx2(ii, jj),
                                                              dz_1_gldx2(ii, jj)*n1_gl(0) - n1_gl(2)*dx_1_gldx2(ii, jj),
                                                              dx_1_gldx2(ii, jj)*n1_gl(1) - n1_gl(0)*dy_1_gldx2(ii, jj)};
                                arma::vec::fixed<3> J2_red = {n2_gl(1)*dz_2_gldx1(ii, jj) - dy_2_gldx1(ii, jj)*n2_gl(2),
                                                              n2_gl(2)*dx_2_gldx1(ii, jj) - dz_2_gldx1(ii, jj)*n2_gl(0),
                                                              n2_gl(0)*dy_2_gldx1(ii, jj) - dx_2_gldx1(ii, jj)*n2_gl(1)};
                                for (size_t q = 0; q < ny; q++) // Loop over Polynomial 2-direction
                                    for (size_t p = 0; p < nx; p++) // Loop over Polynomial 1-direction
                                    {
                                        double dmu0dx1 =  dT1(ii, p) *   T2(jj, q);
                                        double dmu0dx2 =   T1(ii, p) *  dT2(jj, q);
                                        double dmu1dx1 = T1_1(ii, p) *   T2(jj, q) * cw1(ii);
                                        double dmu2dx2 =   T1(ii, p) * T2_2(jj, q) * cw2(jj);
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
                                        A(i+j*nx, p+q*nx) -= dot(q0_mu+q1_mu+q2_mu, nC.row(i+j*nx));
                                    }
                            }
            }
            break;
        }
        default:
            std::println("Only linear and nonlinear analysis are implemented for Wing!");
            exit(EXIT_FAILURE);
    }
}