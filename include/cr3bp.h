#include <iostream>
#include <list>
#include "capd/capdlib.h"
#include "capd/threading/SolverPool.h"
#include "capd/threading/ThreadPool.h"
#include "Constants.h"


#ifndef _CR3BP_H_
#define _CR3BP_H_

// default number of threads: all hardware threads
const int threadsNo = std::thread::hardware_concurrency();


/**
 * Vector field of the CR3BP in the rotating frame.
 * @param [in] params[0] - mu, relative mass of the smaller primary
 * @param [in] params[1] - mu - 1, signed distance offset to the other primary
 */
inline void cr3bpVectorField(capd::autodiff::Node t, capd::autodiff::Node in[], int dimIn, capd::autodiff::Node out[], int dimOut, capd::autodiff::Node params[], int noParams){
    typedef capd::autodiff::Node Node;

    Node xMu = in[0] + params[0]; // params[0] = mu, relative mass of the second body M_2 (Jupiter)
    Node xMj = in[0] + params[1]; // params[1] = params[0] - 1
    Node xMuSquare = xMu^2;       // square
    Node xMjSquare = xMj^2;
    Node ySquare = in[1]^2;
    Node zSquare = in[2]^2;
    Node yzSquare = ySquare + zSquare;
    
    Node factor1 = params[1]*((xMuSquare+yzSquare)^-1.5);
    Node factor2 = params[0]*((xMjSquare+yzSquare)^-1.5);
    Node factor = factor1 - factor2;

    out[0] = in[3];
    out[1] = in[4];
    out[2] = in[5];

    out[3] = in[0] + xMu*factor1 - xMj*factor2 + 2*in[4];
    out[4] = in[1]*(1+factor) - 2*in[3];
    out[5] = in[2]*factor;
}

/**
 * Jacobi integral (the conserved "energy" of the CR3BP) as a map in the rotating frame.
 * @param [in] params[0] - mu, relative mass of the smaller primary
 * @param [in] params[1] - mu - 1, signed distance offset to the other primary
 */
inline void energy(capd::autodiff::Node t, capd::autodiff::Node in[], int dimIn, capd::autodiff::Node out[], int dimOut, capd::autodiff::Node params[], int noParams){
    typedef capd::autodiff::Node Node;
    
    Node xMu = params[0]; // params[0] = mu, relative mass of the second body M_2 (Jupiter)
    Node xMj = params[1]; // params[1] = params[0] - 1

    Node x = in[0];
    Node y = in[1];
    Node z = in[2];

    Node r1 = sqrt( ((x + xMu)^2) + (y^2) + (z^2) );
    Node r2 = sqrt( ((x + xMj)^2) + (y^2) + (z^2) );

    Node omega = (x^2) + (y^2) + 2 * (-xMj/r1 + xMu/r2);
    
    Node dx = in[3];
    Node dy = in[4];
    Node dz = in[5];

    Node kinetic = (dx^2) + (dy^2) + (dz^2);

    out[0] = omega - kinetic;
}

template<typename T>
struct CR3BP {
    typedef capd::vectalg::Matrix<T, 0U, 0U> TMatrix;
    typedef capd::vectalg::Vector<T,0U> TVector;
    typedef capd::map::Map<TMatrix> TMap;

    TMap vf;
    TMap E;
    capd::dynsys::BasicOdeSolver<TMap> solver;
    capd::poincare::CoordinateSection<TMatrix> section_y;
    capd::poincare::CoordinateSection<TMatrix> section_x;
    capd::poincare::BasicPoincareMap<capd::dynsys::BasicOdeSolver<TMap>> pm_x;
    capd::poincare::BasicPoincareMap<capd::dynsys::BasicOdeSolver<TMap>> pm_y_first;
    capd::poincare::BasicPoincareMap<capd::dynsys::BasicOdeSolver<TMap>> pm_y;

    capd::vectalg::MaxNorm<TVector,TMatrix> norm;

    /**
     * The vertical Lyapunov orbits are double symmetric with respect to reflection z->-z and R-symmetry.
     * Their point (x,0,z,0,dy,0) in Fix(R) is mapped by the first crossing P of Pi_y = {y=0}
     * into Fix(S o R):
     * (x,0,z,0,dy,0) -> P(x,0,z,0,dy,0) = (x1,0,z1,dx1,dy1,dz1) = (x1,0,0,0,dy1,dz1)
     * This gives two equations z1=0 and dx1=0; with the energy E(x,0,z,0,dy,0)=e we solve
     * for the three variables (x,z,dy).
     * @param [in] v - an approximate vertical Lyapunov orbit of the form (x,0,z,0,dy,0)
     * @param [in] e - energy level
     * @return - initial condition for vertical Lyapunov orbit (x,0,z,0,dy,0) on the energy level e.
    */
    TVector findVerticalLyapunovOrbit(TVector v, T e){
        TVector u(3);
        do{
            TMatrix D(6,6);
            TVector y = pm_y_first(v,D);
            D = pm_y_first.computeDP(y,D);
            TVector E_grad = E.derivative(v)[0];

            // we want z=0 and dx=0
            u = TVector({y[2],y[3], E(v)[0] - e}); 
            
            // input variables are x,z,dy (0, 2 and 4)
            TMatrix M({{D[2][0],D[2][2],D[2][4]},
                       {D[3][0],D[3][2],D[3][4]},
                       {E_grad[0],E_grad[2],E_grad[4]}});
            
            u = capd::matrixAlgorithms::gauss(M,u);
            v[0] -= u[0];
            v[2] -= u[1];
            v[4] -= u[2];
        } while(norm(u) > 1e-15);
        
        return v;
    }

    CR3BP() :
        vf(cr3bpVectorField,6,6,2),
        E(energy,6,1,2),
        solver(vf,20),
        section_x(6,0),
        section_y(6,1),
        pm_x(solver,section_x),
        pm_y_first(solver,section_y,capd::poincare::Both),
        pm_y(solver,section_y,capd::poincare::PlusMinus)
    {
        vf.setParameter(0,constants::MU);
        vf.setParameter(1,constants::MU-1.);

        E.setParameter(0,constants::MU);
        E.setParameter(1,constants::MU-1.);
    }
};

struct EnergyMapFactory : capd::threading::SolverFactory<capd::IMap> {
    capd::IMap* createSolver() const {
        return new capd::IMap(energy,6,1,2);
    }
};

struct LDEnergyMapFactory : capd::threading::SolverFactory<capd::LDMap> {
    capd::LDMap* createSolver() const {
        return new capd::LDMap(energy,6,1,2);
    }
};

struct CR3BPPool{
    typedef capd::threading::PMap<capd::IPoincareMap,capd::ICoordinateSection> IPMap;
    typedef capd::threading::PMapFactory<capd::IPoincareMap,capd::ICoordinateSection> IPMapFactory;
    typedef capd::threading::SolverPool<IPMap> IPMapPool;

    typedef capd::threading::SolverPool<capd::IMap> IMapPool;
    typedef capd::threading::SolverPool<capd::LDMap> LDMapPool;

    static std::unique_ptr<IPMapPool> pool_X;
    static std::unique_ptr<IPMapPool> pool_Y;
    static std::unique_ptr<IPMapPool> pool_Y_first;

    static std::unique_ptr<IMapPool> pool_E;
    static std::unique_ptr<LDMapPool> pool_LDE;

    // one solver per thread; threads must be the size of the ThreadPool that runs the tasks
    static void init(int threads) {
        pool_X.reset(new IPMapPool(threads, IPMapFactory(cr3bpVectorField,20,6,2,1,capd::ICoordinateSection(6,0),capd::poincare::Both)));
        // P_y: next crossing of Pi_y from + to - (PlusMinus). Near the vertical orbit the
        // crossings alternate, so (P_y)^2 here is \mathcal P_y^4 in the paper.
        pool_Y.reset(new IPMapPool(threads, IPMapFactory(cr3bpVectorField,20,6,2,1,capd::ICoordinateSection(6,1),capd::poincare::PlusMinus)));
        // \mathcal P_y: first crossing of Pi_y in either direction (Both), used in Step 1 and in G.
        // Order 30: at this crossing dy ~ 0.012 is small and dz is large, so the error of the
        // crossing time shows up in z; the higher order gives the tighter enclosure Step 1 needs.
        pool_Y_first.reset(new IPMapPool(threads, IPMapFactory(cr3bpVectorField,30,6,2,1,capd::ICoordinateSection(6,1),capd::poincare::Both)));

        pool_E.reset(new IMapPool(threads, EnergyMapFactory()));
        pool_LDE.reset(new LDMapPool(threads, LDEnergyMapFactory()));
    }
};

std::unique_ptr<CR3BPPool::IPMapPool> CR3BPPool::pool_X;
std::unique_ptr<CR3BPPool::IPMapPool> CR3BPPool::pool_Y;
std::unique_ptr<CR3BPPool::IPMapPool> CR3BPPool::pool_Y_first;
std::unique_ptr<CR3BPPool::IMapPool> CR3BPPool::pool_E;
std::unique_ptr<CR3BPPool::LDMapPool> CR3BPPool::pool_LDE;

void init_cr3bp_pools(int threads = threadsNo) {
    CR3BPPool::init(threads);

    // interval enclosing mu from the theorem; mu - 1 in interval arithmetic, so the
    // consistent pair (mu, mu - 1) of the CR3BP is enclosed
    const capd::Interval mu("0.00095388114032796904","0.00095388114032796904");

    CR3BPPool::pool_X->setParameter(0,mu);
    CR3BPPool::pool_X->setParameter(1,mu-1.);
    CR3BPPool::pool_X->setOrder(20);

    CR3BPPool::pool_Y->setParameter(0,mu);
    CR3BPPool::pool_Y->setParameter(1,mu-1.);
    CR3BPPool::pool_Y->setOrder(20);
    
    CR3BPPool::pool_Y_first->setParameter(0,mu);
    CR3BPPool::pool_Y_first->setParameter(1,mu-1.);
    CR3BPPool::pool_Y_first->setOrder(30);

    CR3BPPool::pool_E->setParameter(0,mu);
    CR3BPPool::pool_E->setParameter(1,mu-1.);

    CR3BPPool::pool_LDE->setParameter(0,constants::MU);
    CR3BPPool::pool_LDE->setParameter(1,constants::MU-1.);
}

#endif