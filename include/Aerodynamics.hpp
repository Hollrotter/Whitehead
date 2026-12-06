#pragma once
#include "Wing.hpp"
#include "Interface.hpp"

class Aerodynamics
{
    std::vector<Wing*> wings;
    std::vector<Interface> interfaces;
    size_t iterations = 100;
    double residualTarget = 1e-10;
    Symmetry sym = Symmetry::none;
    Analysis analysis = Analysis::linear;
    double lambda0 = 2.0;
    double omega = 1.0;
    arma::field<arma::mat> bw;
    Aerodynamics fromWings(std::vector<Wing*>);
public:
    Aerodynamics() = default;
    Aerodynamics(const std::vector<Wing*> &_w, const std::vector<Interface> &_i) : wings(_w), interfaces(_i) {};
    explicit Aerodynamics(const std::vector<Wing*> &_w) : Aerodynamics(fromWings(_w)) {};
    // Sets the dynamic pressure
    void dynamicPressure(double _qdyn)
    {
        std::for_each(wings.begin(), wings.end(), [&](auto& w) { w->dynamicPressure(_qdyn); } );
    }
    // Sets the pitch in degree
    void pitch(const double _alpha)
    {
        std::for_each(wings.begin(), wings.end(), [&](auto& w) { w->pitch(_alpha); } );
    }
    void polarDomain(double _delta)
    {
        std::for_each(wings.begin(), wings.end(), [&](auto& w) { w->polarDomain(_delta); } );
    }
    // Define a symmetry
    void symmetry(Symmetry _sym)
    {
        sym = _sym;
    }
    void checkMesh() const;
    void wake(Wake*);
    void setIterations(const size_t itt)
    {
        iterations = itt;
    }
    void setlambda(double l) pre(l > 0 && "lambda must be postiive!")
    {
        lambda0 = l;
    }
    void setomega(double o) pre(o > 0 && "omega must be positive!")
    {
        omega = o;
    }
    void boundary(const Lagrange::CurveInterpolant* dir, const BC bc)
    {
        boundary(dir, bc, 0);
    }
    template <class C> void boundary(const Lagrange::CurveInterpolant*, const BC, const C);
    void boundary(const Lagrange::CurveInterpolant* dir, const BC bc, const double _r1, const double _r2)
    {
        boundary(dir, bc, _r1, _r2, 0);
    }
    template <class C> void boundary(const Lagrange::CurveInterpolant*, const BC, const double, const double, const C);
    void linear();
    void nonlinear();
    double get_lift()
    {
        return std::accumulate(wings.begin(), wings.end(), 0.0, [](double l, Wing* w){return l + w->lift;});
    }
    double get_moment()
    {
        return std::accumulate(wings.begin(), wings.end(), 0.0, [](double m, Wing* w){return m + w->moment;});
    }
    double get_area()
    {
        return std::accumulate(wings.begin(), wings.end(), 0.0, [](double a, Wing* w){return a + w->get_area();});
    }
    void output(const std::string&);
    void operator()(Symmetry _sym)
    {
        sym = _sym;
    }
private:
    void solve();
};