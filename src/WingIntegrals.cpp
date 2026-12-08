#include "Wing.hpp"

void Wing::integralRight(size_t i, size_t j, size_t n1, size_t n2, double xp)
{
    arma::vec x1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::U:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACA[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACA2[n1]);
            x1_gl  = ((1-xp)* x1 + xp+1)/2;
            dx1_gl = ((1-xp)*dx1 + xp+1)/2;
            w1_gl  = pow((1-xp)/2, 1.5)* w1%sqrt(1+x1_gl);
            dw1_gl = pow((1-xp)/2, 0.5)*dw1/sqrt(1+x1_gl);
            break;
        }
        case Basis::PA:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACA[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACA2[n1]);
            x1_gl  = ((1-xp)* x1 + xp+1)/2;
            dx1_gl = ((1-xp)*dx1 + xp+1)/2;
            w1_gl  = pow((1-xp)/2, 1.5)* w1;
            dw1_gl = pow((1-xp)/2, 0.5)*dw1;
            break;
        }
        default:
        {
            double dx = (1 - xp)/2;
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) = (1 - gl_x.x()) * dx + xp;
                w1_gl(ii) = gl_x.weight*dx;
            }
            dx1_gl = x1_gl;
            if (phi1->basis == Basis::T)
                dw1_gl.zeros();
            else
            {
                dw1_gl = w1_gl;
                w1_gl  %= phi1->weightFunction(x1_gl);
                dw1_gl %= phi1->weightFunctionDerivative(x1_gl);
            }
            break;
        }
    }
    arma::vec x2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::T:
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) =-gl_y.x();
                w2_gl(jj) = gl_y.weight;
            }
            dx2_gl = x2_gl;
            dw2_gl.zeros();
            break;
        case Basis::U:
            x2_gl =-cos(arma::datum::pi*(arma::regspace(0, n2-1)+1)/(n2+1));
            w2_gl = arma::datum::pi/(n2+1)*(1-x2_gl%x2_gl);
            std::tie(dx2_gl, dw2_gl) = convert<NMAX>(n2, GAUJACU2[n2]);
            break;
        case Basis::PA:
            std::tie( x2_gl,  w2_gl) = convert<NMAX>(n2, GAUJACA[n2]);
            std::tie(dx2_gl, dw2_gl) = convert<NMAX>(n2, GAUJACA2[n2]);
            break;
        case Basis::PB:
            std::tie( x2_gl,  w2_gl) = convert<NMAX>(n2, GAUJACB[n2]);
            std::tie(dx2_gl, dw2_gl) = convert<NMAX>(n2, GAUJACB2[n2]);
            break;
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}

void Wing::integralLeft(size_t i, size_t j, size_t n1, size_t n2, double xm)
{
    arma::vec x1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::U:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACB[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACB2[n1]);
            x1_gl  = ((xm+1)* x1 + xm-1)/2;
            dx1_gl = ((xm+1)*dx1 + xm-1)/2;
            w1_gl  = pow((xm+1)/2, 1.5)* w1%sqrt(1-x1_gl);
            dw1_gl = pow((xm+1)/2, 0.5)*dw1/sqrt(1-x1_gl);
            break;
        }
        case Basis::PB:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACB[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACB2[n1]);
            x1_gl  = ((xm+1)* x1 + xm-1)/2;
            dx1_gl = ((xm+1)*dx1 + xm-1)/2;
            w1_gl  = pow((xm+1)/2, 1.5)* w1;
            dw1_gl = pow((xm+1)/2, 0.5)*dw1;
            break;
        }
        default:
        {
            double dx = (xm + 1)/2;
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) = (1 - gl_x.x()) * dx - 1;
                w1_gl(ii) = gl_x.weight*dx;
            }
            dx1_gl = x1_gl;
            if (phi1->basis == Basis::T)
                dw1_gl.zeros();
            else
            {
                dw1_gl = w1_gl;
                w1_gl  %= phi1->weightFunction(x1_gl);
                dw1_gl %= phi1->weightFunctionDerivative(x1_gl);
            }
            break;
        }
    }
    arma::vec x2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::T:
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) =-gl_y.x();
                w2_gl(jj) = gl_y.weight;
            }
            dx2_gl = x2_gl;
            dw2_gl.zeros();
            break;
        case Basis::U:
            x2_gl =-cos(arma::datum::pi*(arma::regspace(0, n2-1)+1)/(n2+1));
            w2_gl = arma::datum::pi/(n2+1)*(1-x2_gl%x2_gl);
            std::tie(dx2_gl, dw2_gl) = convert<NMAX>(n2, GAUJACU2[n2]);
            break;
        case Basis::PA:
            std::tie( x2_gl,  w2_gl) = convert<NMAX>(n2, GAUJACA[n2]);
            std::tie(dx2_gl, dw2_gl) = convert<NMAX>(n2, GAUJACA2[n2]);
            break;
        case Basis::PB:
            std::tie( x2_gl,  w2_gl) = convert<NMAX>(n2, GAUJACB[n2]);
            std::tie(dx2_gl, dw2_gl) = convert<NMAX>(n2, GAUJACB2[n2]);
            break;
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}

void Wing::integralUpper(size_t i, size_t j, size_t n1, size_t n2, double yp)
{
    arma::vec x1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::T:
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) =-gl_x.x();
                w1_gl(ii) = gl_x.weight;
            }
            dx1_gl = x1_gl;
            dw1_gl.zeros();
            break;
        case Basis::U:
            x1_gl =-cos(arma::datum::pi*(arma::regspace(0, n1-1)+1)/(n1+1));
            w1_gl = arma::datum::pi/(n1+1)*(1-x1_gl%x1_gl);
            std::tie(dx1_gl, dw1_gl) = convert<NMAX>(n1, GAUJACU2[n1]);
            break;
        case Basis::PA:
            std::tie( x1_gl,  w1_gl) = convert<NMAX>(n1, GAUJACA[n1]);
            std::tie(dx1_gl, dw1_gl) = convert<NMAX>(n1, GAUJACA2[n1]);
            break;
        case Basis::PB:
            std::tie( x1_gl,  w1_gl) = convert<NMAX>(n1, GAUJACB[n1]);
            std::tie(dx1_gl, dw1_gl) = convert<NMAX>(n1, GAUJACB2[n1]);
            break;
    }

    arma::vec x2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::U:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACA[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACA2[n2]);
            x2_gl  = ((1-yp)* x2 + yp+1)/2;
            dx2_gl = ((1-yp)*dx2 + yp+1)/2;
            w2_gl  = pow((1-yp)/2, 1.5)* w2%sqrt(1+x2_gl);
            dw2_gl = pow((1-yp)/2, 0.5)*dw2/sqrt(1+x2_gl);
            break;
        }
        case Basis::PA:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACA[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACA2[n2]);
            x2_gl  = ((1-yp)* x2 + yp+1)/2;
            dx2_gl = ((1-yp)*dx2 + yp+1)/2;
            w2_gl  = pow((1-yp)/2, 1.5)* w2;
            dw2_gl = pow((1-yp)/2, 0.5)*dw2;
            break;
        }
        default:
        {
            double dy = (1 - yp)/2;
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) = (1 - gl_y.x()) * dy + yp;
                w2_gl(jj) = gl_y.weight*dy;
            }
            dx2_gl = x2_gl;
            if (phi2->basis == Basis::T)
                dw2_gl.zeros();
            else
            {
                dw2_gl = w2_gl;
                w2_gl  %= phi2->weightFunction(x2_gl);
                dw2_gl %= phi2->weightFunctionDerivative(x2_gl);
            }
            break;
        }
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}

void Wing::integralLower(size_t i, size_t j, size_t n1, size_t n2, double ym)
{
    arma::vec x1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::T:
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) =-gl_x.x();
                w1_gl(ii) = gl_x.weight;
            }
            dx1_gl = x1_gl;
            dw1_gl.zeros();
            break;
        case Basis::U:
            x1_gl =-cos(arma::datum::pi*(arma::regspace(0, n1-1)+1)/(n1+1));
            w1_gl = arma::datum::pi/(n1+1)*(1-x1_gl%x1_gl);
            std::tie(dx1_gl, dw1_gl) = convert<NMAX>(n1, GAUJACU2[n1]);
            break;
        case Basis::PA:
            std::tie( x1_gl,  w1_gl) = convert<NMAX>(n1, GAUJACA[n1]);
            std::tie(dx1_gl, dw1_gl) = convert<NMAX>(n1, GAUJACA2[n1]);
            break;
        case Basis::PB:
            std::tie( x1_gl,  w1_gl) = convert<NMAX>(n1, GAUJACB[n1]);
            std::tie(dx1_gl, dw1_gl) = convert<NMAX>(n1, GAUJACB2[n1]);
            break;
    }

    arma::vec x2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::U:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACB[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACB2[n2]);
            x2_gl  = ((ym+1)* x2 + ym-1)/2;
            dx2_gl = ((ym+1)*dx2 + ym-1)/2;
            w2_gl  = pow((ym+1)/2, 1.5)* w2%sqrt(1-x2_gl);
            dw2_gl = pow((ym+1)/2, 0.5)*dw2/sqrt(1-x2_gl);
            break;
        }
        case Basis::PB:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACB[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACB2[n2]);
            x2_gl  = ((ym+1)* x2 + ym-1)/2;
            dx2_gl = ((ym+1)*dx2 + ym-1)/2;
            w2_gl  = pow((ym+1)/2, 1.5)* w2;
            dw2_gl = pow((ym+1)/2, 0.5)*dw2;
            break;
        }
        default:
        {
            double dy = (ym + 1)/2;
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) = (1 - gl_y.x()) * dy - 1;
                w2_gl(jj) = gl_y.weight*dy;
            }
            dx2_gl = x2_gl;
            if (phi2->basis == Basis::T)
                dw2_gl.zeros();
            else
            {
                dw2_gl = w2_gl;
                w2_gl  %= phi2->weightFunction(x2_gl);
                dw2_gl %= phi2->weightFunctionDerivative(x2_gl);
            }
            break;
        }
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}

void Wing::integralLowerRight(size_t i, size_t j, size_t n1, size_t n2, double xp, double yp)
{
    arma::vec x1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::U:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACA[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACA2[n1]);
            x1_gl  = ((1-xp)* x1 + xp+1)/2;
            dx1_gl = ((1-xp)*dx1 + xp+1)/2;
            w1_gl  = pow((1-xp)/2, 1.5)* w1%sqrt(1+x1_gl);
            dw1_gl = pow((1-xp)/2, 0.5)*dw1/sqrt(1+x1_gl);
            break;
        }
        case Basis::PA:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACA[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACA2[n1]);
            x1_gl  = ((1-xp)* x1 + xp+1)/2;
            dx1_gl = ((1-xp)*dx1 + xp+1)/2;
            w1_gl  = pow((1-xp)/2, 1.5)* w1;
            dw1_gl = pow((1-xp)/2, 0.5)*dw1;
            break;
        }
        default:
        {
            double dx = (1 - xp)/2;
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) = (1 - gl_x.x()) * dx + xp;
                w1_gl(ii) = gl_x.weight*dx;
            }
            dx1_gl = x1_gl;
            if (phi1->basis == Basis::T)
                dw1_gl.zeros();
            else
            {
                dw1_gl = w1_gl;
                w1_gl  %= phi1->weightFunction(x1_gl);
                dw1_gl %= phi1->weightFunctionDerivative(x1_gl);
            }
            break;
        }
    }
    arma::vec x2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::U:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACB[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACB2[n2]);
            x2_gl  = ((yp+1)* x2 + yp-1)/2;
            dx2_gl = ((yp+1)*dx2 + yp-1)/2;
            w2_gl  = pow((yp+1)/2, 1.5)* w2%sqrt(1-x2_gl);
            dw2_gl = pow((yp+1)/2, 0.5)*dw2/sqrt(1-x2_gl);
            break;
        }
        case Basis::PB:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACB[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACB2[n2]);
            x2_gl  = ((yp+1)* x2 + yp-1)/2;
            dx2_gl = ((yp+1)*dx2 + yp-1)/2;
            w2_gl  = pow((yp+1)/2, 1.5)* w2;
            dw2_gl = pow((yp+1)/2, 0.5)*dw2;
            break;
        }
        default:
        {
            double dy = (yp + 1)/2;
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) = (1 - gl_y.x()) * dy - 1;
                w2_gl(jj) = gl_y.weight*dy;
            }
            dx2_gl = x2_gl;
            if (phi2->basis == Basis::T)
                dw2_gl.zeros();
            else
            {
                dw2_gl = w2_gl;
                w2_gl  %= phi2->weightFunction(x2_gl);
                dw2_gl %= phi2->weightFunctionDerivative(x2_gl);
            }
            break;
        }
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}

void Wing::integralLowerLeft(size_t i, size_t j, size_t n1, size_t n2, double xp, double ym)
{
    arma::vec x1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::U:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACB[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACB2[n1]);
            x1_gl  = ((xp+1)* x1 + xp-1)/2;
            dx1_gl = ((xp+1)*dx1 + xp-1)/2;
            w1_gl  = pow((xp+1)/2, 1.5)* w1%sqrt(1-x1_gl);
            dw1_gl = pow((xp+1)/2, 0.5)*dw1/sqrt(1-x1_gl);
            break;
        }
        case Basis::PB:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACB[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACB2[n1]);
            x1_gl  = ((xp+1)* x1 + xp-1)/2;
            dx1_gl = ((xp+1)*dx1 + xp-1)/2;
            w1_gl  = pow((xp+1)/2, 1.5)* w1;
            dw1_gl = pow((xp+1)/2, 0.5)*dw1;
            break;
        }
        default:
        {
            double dx = (xp + 1)/2;
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) = (1 - gl_x.x()) * dx - 1;
                w1_gl(ii) = gl_x.weight*dx;
            }
            dx1_gl = x1_gl;
            if (phi1->basis == Basis::T)
                dw1_gl.zeros();
            else
            {
                dw1_gl = w1_gl;
                w1_gl  %= phi1->weightFunction(x1_gl);
                dw1_gl %= phi1->weightFunctionDerivative(x1_gl);
            }
            break;
        }
    }
    arma::vec x2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::U:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACB[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACB2[n2]);
            x2_gl  = ((ym+1)* x2 + ym-1)/2;
            dx2_gl = ((ym+1)*dx2 + ym-1)/2;
            w2_gl  = pow((ym+1)/2, 1.5)* w2%sqrt(1-x2_gl);
            dw2_gl = pow((ym+1)/2, 0.5)*dw2/sqrt(1-x2_gl);
            break;
        }
        case Basis::PB:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACB[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACB2[n2]);
            x2_gl  = ((ym+1)* x2 + ym-1)/2;
            dx2_gl = ((ym+1)*dx2 + ym-1)/2;
            w2_gl  = pow((ym+1)/2, 1.5)* w2;
            dw2_gl = pow((ym+1)/2, 0.5)*dw2;
            break;
        }
        default:
        {
            double dy = (ym + 1)/2;
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) = (1 - gl_y.x()) * dy - 1;
                w2_gl(jj) = gl_y.weight*dy;
            }
            dx2_gl = x2_gl;
            if (phi2->basis == Basis::T)
                dw2_gl.zeros();
            else
            {
                dw2_gl = w2_gl;
                w2_gl  %= phi2->weightFunction(x2_gl);
                dw2_gl %= phi2->weightFunctionDerivative(x2_gl);
            }
            break;
        }
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}

void Wing::integralUpperRight(size_t i, size_t j, size_t n1, size_t n2, double xm, double yp)
{
    arma::vec x1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::U:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACA[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACA2[n1]);
            x1_gl  = ((1-xm)* x1 + xm+1)/2;
            dx1_gl = ((1-xm)*dx1 + xm+1)/2;
            w1_gl  = pow((1-xm)/2, 1.5)* w1%sqrt(1+x1_gl);
            dw1_gl = pow((1-xm)/2, 0.5)*dw1/sqrt(1+x1_gl);
            break;
        }
        case Basis::PA:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACA[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACA2[n1]);
            x1_gl  = ((1-xm)* x1 + xm+1)/2;
            dx1_gl = ((1-xm)*dx1 + xm+1)/2;
            w1_gl  = pow((1-xm)/2, 1.5)* w1;
            dw1_gl = pow((1-xm)/2, 0.5)*dw1;
            break;
        }
        default:
        {
            double dx = (1 - xm)/2;
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) = (1 - gl_x.x()) * dx + xm;
                w1_gl(ii) = gl_x.weight*dx;
            }
            dx1_gl = x1_gl;
            if (phi1->basis == Basis::T)
                dw1_gl.zeros();
            else
            {
                dw1_gl = w1_gl;
                w1_gl  %= phi1->weightFunction(x1_gl);
                dw1_gl %= phi1->weightFunctionDerivative(x1_gl);
            }
            break;
        }
    }
    arma::vec x2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::U:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACA[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACA2[n2]);
            x2_gl  = ((1-yp)* x2 + yp+1)/2;
            dx2_gl = ((1-yp)*dx2 + yp+1)/2;
            w2_gl  = pow((1-yp)/2, 1.5)* w2%sqrt(1+x2_gl);
            dw2_gl = pow((1-yp)/2, 0.5)*dw2/sqrt(1+x2_gl);
            break;
        }
        case Basis::PA:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACA[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACA2[n2]);
            x2_gl  = ((1-yp)* x2 + yp+1)/2;
            dx2_gl = ((1-yp)*dx2 + yp+1)/2;
            w2_gl  = pow((1-yp)/2, 1.5)* w2;
            dw2_gl = pow((1-yp)/2, 0.5)*dw2;
            break;
        }
        default:
        {
            double dy = (1 - yp)/2;
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) = (1 - gl_y.x()) * dy + yp;
                w2_gl(jj) = gl_y.weight*dy;
            }
            dx2_gl = x2_gl;
            if (phi2->basis == Basis::T)
                dw2_gl.zeros();
            else
            {
                dw2_gl = w2_gl;
                w2_gl  %= phi2->weightFunction(x2_gl);
                dw2_gl %= phi2->weightFunctionDerivative(x2_gl);
            }
            break;
        }
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}

void Wing::integralUpperLeft(size_t i, size_t j, size_t n1, size_t n2, double xm, double ym)
{
    arma::vec x1_gl(n1, arma::fill::none), dx1_gl(n1, arma::fill::none);
    arma::vec w1_gl(n1, arma::fill::none), dw1_gl(n1, arma::fill::none);
    switch (phi1->basis)
    {
        case Basis::U:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACB[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACB2[n1]);
            x1_gl  = ((xm+1)* x1 + xm-1)/2;
            dx1_gl = ((xm+1)*dx1 + xm-1)/2;
            w1_gl  = pow((xm+1)/2, 1.5)* w1%sqrt(1-x1_gl);
            dw1_gl = pow((xm+1)/2, 0.5)*dw1/sqrt(1-x1_gl);
            break;
        }
        case Basis::PB:
        {
            auto [ x1,  w1] = convert<NMAX>(n1, GAUJACB[n1]);
            auto [dx1, dw1] = convert<NMAX>(n1, GAUJACB2[n1]);
            x1_gl  = ((xm+1)* x1 + xm-1)/2;
            dx1_gl = ((xm+1)*dx1 + xm-1)/2;
            w1_gl  = pow((xm+1)/2, 1.5)* w1;
            dw1_gl = pow((xm+1)/2, 0.5)*dw1;
            break;
        }
        default:
        {
            double dx = (xm + 1)/2;
            for (size_t ii = 0; ii < n1; ii++)
            {
                fastgl::QuadPair gl_x = fastgl::GLPair(n1, ii+1);
                x1_gl(ii) = (1 - gl_x.x()) * dx - 1;
                w1_gl(ii) = gl_x.weight*dx;
            }
            dx1_gl = x1_gl;
            if (phi1->basis == Basis::T)
                dw1_gl.zeros();
            else
            {
                dw1_gl = w1_gl;
                w1_gl  %= phi1->weightFunction(x1_gl);
                dw1_gl %= phi1->weightFunctionDerivative(x1_gl);
            }
            break;
        }
    }
    arma::vec x2_gl(n2, arma::fill::none), dx2_gl(n2, arma::fill::none);
    arma::vec w2_gl(n2, arma::fill::none), dw2_gl(n2, arma::fill::none);
    switch (phi2->basis)
    {
        case Basis::U:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACA[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACA2[n2]);
            x2_gl  = ((1-ym)* x2 + ym+1)/2;
            dx2_gl = ((1-ym)*dx2 + ym+1)/2;
            w2_gl  = pow((1-ym)/2, 1.5)* w2%sqrt(1+x2_gl);
            dw2_gl = pow((1-ym)/2, 0.5)*dw2/sqrt(1+x2_gl);
            break;
        }
        case Basis::PA:
        {
            auto [ x2,  w2] = convert<NMAX>(n2, GAUJACA[n2]);
            auto [dx2, dw2] = convert<NMAX>(n2, GAUJACA2[n2]);
            x2_gl  = ((1-ym)* x2 + ym+1)/2;
            dx2_gl = ((1-ym)*dx2 + ym+1)/2;
            w2_gl  = pow((1-ym)/2, 1.5)* w2;
            dw2_gl = pow((1-ym)/2, 0.5)*dw2;
            break;
        }
        default:
        {
            double dy = (1 - ym)/2;
            for (size_t jj = 0; jj < n2; jj++)
            {
                fastgl::QuadPair gl_y = fastgl::GLPair(n2, jj+1);
                x2_gl(jj) = (1 - gl_y.x()) * dy + ym;
                w2_gl(jj) = gl_y.weight*dy;
            }
            dx2_gl = x2_gl;
            if (phi2->basis == Basis::T)
                dw2_gl.zeros();
            else
            {
                dw2_gl = w2_gl;
                w2_gl  %= phi2->weightFunction(x2_gl);
                dw2_gl %= phi2->weightFunctionDerivative(x2_gl);
            }
            break;
        }
    }

    if (analysis == Analysis::linear)
        integralLinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
    else
        integralNonlinearEval(i, j, n1, n2, x1_gl, x2_gl, dx1_gl, dx2_gl, w1_gl, w2_gl, dw1_gl, dw2_gl);
}