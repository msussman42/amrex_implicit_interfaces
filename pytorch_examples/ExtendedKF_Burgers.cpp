#include <torch/torch.h>
#include <iostream>
#include <vector>
#include <cmath>

// newer method: Unscented KF
// Kalman filter problem:
// x_{k+1}=F x_{k} + w
// z_{k+1}=Hx_{k+1} + r
// boundary conditions? initial conditions?
//   i) for initial conditions, make the associated initial distribution
//   function correspond to a delta function: mean=0 variance=0
//   ii) for boundary conditions:
//      iia) Fx=x at the wall.
//      iib) the associated process and observation noise is also drawn
//           from a delta function.
// linearize then discretize vs discretize then linearize?
// "if" statements? sparse matrix?
// 1D Viscous Burgers' Equation: u_t + u * u_x = nu * u_xx (Periodic BCs)
torch::Tensor burgers_step(const torch::Tensor& u, double dt, double dx, double nu) {
    // Periodic shifts using torch::roll
    auto u_right = torch::roll(u, -1, 0); // u_{i+1}
    auto u_left  = torch::roll(u,  1, 0); // u_{i-1}

    // Central difference for diffusion: (u_{i+1} - 2u_i + u_{i-1}) / dx^2
    auto diff = nu * (u_right - 2.0 * u + u_left) / (dx * dx);

    // Conservative flux form for advection: -0.5 * (u^2)_x using central diff
    // (For strong shocks, replace with Godunov or Lax-Friedrichs flux)
    // Lax Friedrichs:
    // (u^{n+1}_{m} -(u^{n}_{m-1}+u^{n}_{m+1})/2)/dt + 
    //    (f(u^{n}_{m+1})-f(u^{n}_{m-1}))/(2 dx)=0
    // (u^{n+1}_{m} -(u^{n}_{m-1}-2 u^{n}_{m}+u^{n}_{m+1})/2-u^{n}_{m})/dt + 
    //    (f(u^{n}_{m+1})-f(u^{n}_{m-1}))/(2 dx)=0
    // (u^{n+1}_{m}-u^{n}_{m})/dt + (flux difference)=(u^{n}_{m-1}-2 u^{n}_{m}+u^{n}_{m+1})/(2 dt)=
    // (dx^{2}/dt)*(u^{n}_{m-1}-2 u^{n}_{m}+u^{n}_{m+1})
    // RHS \approx (dx^{2}/dt)\Delta u
    // stable if |u dt|<=dx
    auto flux = 0.5 * u * u;
    auto flux_right = torch::roll(flux, -1, 0);
    auto flux_left  = torch::roll(flux,  1, 0);
    auto adv = -(flux_right - flux_left) / (2.0 * dx);

    return u + dt * (adv + diff);
}

// Compute exact Jacobian J = df/du via LibTorch Autograd
torch::Tensor compute_jacobian(const torch::Tensor& u_in, double dt, double dx, double nu) {
    int64_t N = u_in.size(0);
    auto u = u_in.detach().clone().set_requires_grad(true);
    auto u_next = burgers_step(u, dt, dx, nu);

    auto J = torch::zeros({N, N}, u.options());
    for (int64_t i = 0; i < N; ++i) {
        // Compute i-th row of Jacobian: grad(u_next[i], u)
        auto grad_outputs = torch::zeros_like(u_next);
        grad_outputs[i] = 1.0;

        auto grads = torch::autograd::grad(
            {u_next}, {u}, {grad_outputs},
            /*retain_graph=*/(i < N - 1),
            /*create_graph=*/false
        );
        J[i] = grads[0];
    }
    return J;
}

int main() {
    torch::manual_seed(42);
    auto opts = torch::TensorOptions().dtype(torch::kDouble);

    // 1. Domain and Physics Parameters
    const int64_t N = 64;             // Spatial grid points
    const double L = 2.0 * M_PI;      // Domain length
    const double dx = L / N;
    const double nu = 0.05;           // Kinematic viscosity
    const double dt = 0.005;          // Time step (satisfies CFL & diffusion stability)
    const int steps = 200;

    auto x = torch::linspace(0, L - dx, N, opts);

    // 2. True Initial State & Noisy EKF Initial Guess
    auto u_true = torch::sin(x) + 0.5 * torch::cos(2.0 * x);
    auto u_est  = u_true + 0.3 * torch::randn({N}, opts); // Perturbed initial guess

    // 3. Observation Operator H (Observe every 4th grid point)
    std::vector<int64_t> obs_indices;
    for (int64_t i = 0; i < N; i += 4) obs_indices.push_back(i);
    const int64_t M = obs_indices.size();

    auto H = torch::zeros({M, N}, opts);
    for (int64_t m = 0; m < M; ++m) {
        H[m][obs_indices[m]] = 1.0;
    }

    // 4. EKF Covariance Matrices
    double q_std = 1e-3; // Model error std
    double r_std = 5e-2; // Sensor noise std

    auto P = 0.1 * torch::eye(N, opts);               // State error covariance
    auto Q = (q_std * q_std) * torch::eye(N, opts);   // Process noise covariance
    auto R = (r_std * r_std) * torch::eye(M, opts);   // Measurement noise covariance
    auto I = torch::eye(N, opts);

    std::cout << "Step | Prior RMSE | Posterior RMSE\n";
    std::cout << "----------------------------------\n";

    // 5. Time-Stepping & Data Assimilation Loop
    for (int k = 1; k <= steps; ++k) {
        // --- Advance True System ---
        u_true = burgers_step(u_true, dt, dx, nu);

        // --- EKF PREDICT STEP ---
        // Propagate state estimate through nonlinear PDE
        auto u_pred = burgers_step(u_est, dt, dx, nu);
        
        // Linearize PDE around current estimate
        auto F = compute_jacobian(u_est, dt, dx, nu);
        
        // Propagate covariance: P_pred = F * P * F^T + Q
        auto P_pred = torch::matmul(torch::matmul(F, P), F.t()) + Q;

        double prior_rmse = torch::sqrt(torch::mean(torch::pow(u_pred - u_true, 2))).item<double>();

        // --- EKF UPDATE STEP (Assimilate observations every 5 steps) ---
        if (k % 5 == 0) {
            // Generate synthetic noisy observation
            auto y = torch::mv(H, u_true) + r_std * torch::randn({M}, opts);

            // Innovation: y - H * u_pred
            auto innovation = y - torch::mv(H, u_pred);

            // Innovation covariance: S = H * P_pred * H^T + R
            auto HP = torch::matmul(H, P_pred);
            auto S = torch::matmul(HP, H.t()) + R;

            // Kalman Gain: K = P_pred * H^T * S^-1 (using linalg_solve for stability)
            // Solve S^T * K^T = H * P_pred^T  =>  K = (solve(S, H * P_pred))^T
            auto K = torch::linalg_solve(S, HP, /*left=*/true).t();

            // Update state estimate
            u_est = u_pred + torch::mv(K, innovation);

            // Update covariance (Joseph form for numerical symmetry/positivity)
            auto I_KH = I - torch::matmul(K, H);
            P = torch::matmul(torch::matmul(I_KH, P_pred), I_KH.t()) 
                + torch::matmul(torch::matmul(K, R), K.t());
        } else {
            u_est = u_pred;
            P = P_pred;
        }

        if (k % 20 == 0) {
            double post_rmse = torch::sqrt(torch::mean(torch::pow(u_est - u_true, 2))).item<double>();
            std::cout << std::setw(4) << k << " | "
                      << std::fixed << std::setprecision(5) << prior_rmse << "    | "
                      << post_rmse << "\n";
        }
    }

    return 0;
}

