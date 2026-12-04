#include <torch/torch.h>
#include <iostream>
#include <functional>

//1. u_{0}=\hat{u}_{0}+q_{0}  q_{0}\sim N(0,P_{0})  (Aleatoric uncertainty)
//2. u_{k}=F u_{k-1} + q_{k}  q_{k}\sim N(0,Q_{k}) k=1,\ldots,K
//3. z_{k}=H u_{k} + r_{k}    r_{k}\sim N(0,R_{k}) k=1,\ldots,K
//Data assimilation problem: given P_{0},\hat{u}_{0}, F,Q,R,H,z_{k}, find the best approximation to
//u_{k}.
//A way to compare data assimilation techniques:
//1. run a number of "realization" tests and compare u_{k}^{approximate} to u_{k}.
// for i=1,\ldots,N_{realization}
//  a) "forward problem" steps 1,2,3
//  b) using the z_{k} derived from step (a), use the filtering method (KF or ENKF or ENSF), make an
//     approximation to u_{k}.

class KalmanFilter {
public:

	//Future: upwind method u_t + a(x,t)u_x=0
	//or conservation form upwind method u_t + (a(x,t)u)_x=0
	//Also future detection of collapse for nonlinear problems:
	//compare "N samples" to "2N samples"; is the KL 
	//(Kullback-Leibler) divergence close to 0?
	//Q=approximation
	//P=truth
	//D_{KL}(P||Q)=sum_x P(x)log(P/Q)
    KalmanFilter(
        int state_dim,
        int obs_dim,
        torch::Tensor F, //state transition matrix
        torch::Tensor H, // Measurement matrix
        torch::Tensor Q, // process noise covariance
        torch::Tensor R, // measurement noise covariance
        torch::Tensor P, // Initial estimate error covariance
        torch::Tensor x0, // Initial state estimate (mean)
        torch::Device device = torch::kCPU
    ) : nx_(state_dim),
        nz_(obs_dim),
        F_(F.to(device)),
        H_(H.to(device)),
        Q_(Q.to(device)),
        R_(R.to(device)),
        P_(P.to(device)),
        PQ_(P.to(device)),
        x_(x0.to(device)),
        device_(device) {
        
        I_ = torch::eye(x_.size(0), x_.options());
        L_Q_ = torch::linalg_cholesky(Q_);
    }

    void initialize(
      torch::Tensor& x0, 
      const torch::Tensor& P0) {

//P0=L_P0 * L_P0^*
//   auto L_P0 = torch::linalg_cholesky(P0.to(device_));
//   auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
//   auto noise = torch::randn({nx_},opts); 
//   x_ = x0.to(device_) + torch::matmul(noise, L_P0.t());
     x_ = x0.to(device_);
     P_ = P0.to(device_);
     PQ_ = P0.to(device_);
    }

    torch::Tensor predict(double alpha,int n) {

        x_ = torch::matmul(F_, x_);
//      auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
//      auto noise = torch::randn({nx_},opts); 
//      x_ = x_ + torch::matmul(noise, L_Q_.t());
        P_ = torch::matmul(torch::matmul(F_, P_), F_.transpose(0, 1)) + Q_;
        PQ_ = torch::matmul(torch::matmul(F_, PQ_), F_.transpose(0, 1)) + Q_;
        return x_;

    }

    torch::Tensor update(const torch::Tensor& z) {
        torch::Tensor z_dev = z.to(device_); // [nz]

        // Innovation (residual): y = z - H * x
        auto y = z - torch::matmul(H_, x_);

        // Innovation covariance: S = H * P * H^T + R
        auto PHt = torch::matmul(P_, H_.transpose(0, 1));
        auto S = torch::matmul(H_, PHt) + R_;

        // Optimal Kalman Gain: K = P * H^T * S^-1
        // Using linalg_solve (S * K^T = (P * H^T)^T) is 
	// more numerically stable than matrix inverse
        auto K = torch::linalg_solve(S, PHt.transpose(0, 1)).transpose(0, 1);

        x_ = x_ + torch::matmul(K, y);

        auto I_KH = I_ - torch::matmul(K, H_);
        P_ = torch::matmul(torch::matmul(I_KH, P_), I_KH.transpose(0, 1))
           + torch::matmul(torch::matmul(K, R_), K.transpose(0, 1));

        return x_;

    }

    torch::Tensor get_covariance() const {
        auto P_output = P_;
        return P_output;
    }

    torch::Tensor get_covariancePQ() const {
        auto PQ_output = PQ_;
        return PQ_output;
    }

private:
    int nx_, nz_;
    torch::Tensor F_,H_,Q_, R_, P_,x_,I_,L_Q_,PQ_;
    torch::Device device_;
};



class EnsembleKalmanFilter {
public:
    using DynamicsFn = std::function<torch::Tensor(
	torch::Tensor&, /* u */
	double,  /* alpha */
	int)>;   /* n */
    using ObsFn = std::function<torch::Tensor(torch::Tensor&)>;

    EnsembleKalmanFilter(
        int ensemble_size,
        int state_dim,
        int obs_dim,
        DynamicsFn f,
        ObsFn h,
        torch::Tensor Q,
        torch::Tensor R,
        torch::Device device = torch::kCPU
    ) : N_(ensemble_size),
        nx_(state_dim),
        nz_(obs_dim),
        f_(std::move(f)),
        h_(std::move(h)),
        Q_(Q.to(device)),
        R_(R.to(device)),
        device_(device) {
        
        // Precompute Cholesky factors for sampling Gaussian process & measurement noise
        L_Q_ = torch::linalg_cholesky(Q_);
        L_R_ = torch::linalg_cholesky(R_);
    }

    // Initialize ensemble around an initial state mean and covariance
    void initialize(
      torch::Tensor& x0, 
      const torch::Tensor& P0) {

      //P0=L_P0 * L_P0^*
     auto L_P0 = torch::linalg_cholesky(P0.to(device_));
     auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
     auto noise = torch::randn({N_, nx_},opts); 
      // Ensemble shape: [N, nx]
     ensemble_ = x0.to(device_).unsqueeze(0) + torch::matmul(noise, L_P0.t());
    }

    // Forecast (Predict) Step
    void predict(double alpha,int n) {
        // Propagate each ensemble member through the nonlinear dynamics
        // f_ expects [N, nx] and returns [N, nx]
        ensemble_ = f_(ensemble_,alpha,n);

        // Add process noise: w ~ N(0, Q)
        auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
        auto w = torch::matmul( torch::randn({N_, nx_},opts),L_Q_.t() );
        ensemble_ = ensemble_ + w;
    }

    // Analysis (Update) Step using Perturbed Observations
    void update(const torch::Tensor& z) {

     auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
     auto z_dev = z.to(device_); // [nz]

      // 1. Map ensemble into observation space: [N, nz]
     auto Z_ens = h_(ensemble_);

      // 2. Compute ensemble means
     auto x_mean = ensemble_.mean(0, /*keepdim=*/true); // [1, nx]
     auto z_mean = Z_ens.mean(0, /*keepdim=*/true);     // [1, nz]

      // 3. Compute ensemble anomalies (deviations from the mean)
     auto A_x = ensemble_ - x_mean; // [N, nx]
     auto A_z = Z_ens - z_mean;     // [N, nz]

      // 4. Compute sample covariances: P_xz and P_zz
     double norm = 1.0 / static_cast<double>(N_ - 1);
     auto P_xz = norm * torch::matmul(A_x.t(), A_z);//[nx, nz]
     auto P_zz = norm * torch::matmul(A_z.t(), A_z) + R_;//[nz, nz]

     // 5. Compute Kalman Gain: K = P_xz * P_zz^{-1}
     // Using torch::linalg_solve on transposes avoids 
     // explicit matrix inversion:
     // P_zz * K^T = P_xz^T  =>  K = (P_zz^{-1} * P_xz^T)^T
     auto K = torch::linalg_solve(P_zz, P_xz.t(),/*left=*/true).t(); // [nx, nz]

     // 6. Generate perturbed observations for each ensemble member
     auto v = torch::matmul( torch::randn({N_, nz_},opts), L_R_.t());
     auto Z_perturbed = z_dev.unsqueeze(0) + v; // [N, nz]

     // 7. Update ensemble members
     auto innovation = Z_perturbed - Z_ens; // [N, nz]
     ensemble_ = ensemble_ + torch::matmul(innovation, K.t()); // [N, nx]
    }

    torch::Tensor get_mean() const {
        return ensemble_.mean(0);
    }

    torch::Tensor get_covariance() const {
        auto A_x = ensemble_ - ensemble_.mean(0, true);
        return torch::matmul(A_x.t(), A_x) / static_cast<double>(N_ - 1);
    }

private:
    int N_, nx_, nz_;
    DynamicsFn f_;
    ObsFn h_;
    torch::Tensor Q_, R_, L_Q_, L_R_;
    torch::Tensor ensemble_;
    torch::Device device_;
};


class EnsembleScoreFilter {
public:
    using DynamicsFn = std::function<torch::Tensor(
	torch::Tensor&, /* u */
	double,  /* alpha */
	int)>;   /* n */
    using ObsFn = std::function<torch::Tensor(
        torch::Tensor&)>; /* u */
    using ObsJacFn = std::function<torch::Tensor(
        torch::Tensor&)>; /* u */

    EnsembleScoreFilter(
        double stiffness_parameter,
        double eps_alpha,
        int ensemble_size,
        int state_dim,
        int obs_dim,
        DynamicsFn f,
        ObsFn h,
        ObsJacFn hJac,
        torch::Tensor Q,
        torch::Tensor R,
        torch::Device device = torch::kCPU
    ) : stiffness_parameter_(stiffness_parameter),
        eps_alpha_(eps_alpha),
        N_(ensemble_size),
        nx_(state_dim),
        nz_(obs_dim),
        f_(std::move(f)),
        h_(std::move(h)),
        hJac_(std::move(hJac)),
        Q_(Q.to(device)),
        R_(R.to(device)),
        device_(device) {
        
        // Precompute Cholesky factors for sampling Gaussian process & measurement noise
        L_Q_ = torch::linalg_cholesky(Q_);
        L_R_ = torch::linalg_cholesky(R_);

        //stiffness_parameter_ * dt_ < 1
        //dt_<1/stiffness_parameter_
        time_steps_=100;
        r_time_steps_=time_steps_;
        dt_=1.0/r_time_steps_;
        while (dt_>1.0/stiffness_parameter_) {
         dt_=0.5*dt_;
         time_steps_=time_steps_*2;
         r_time_steps_=r_time_steps_*2.0;
        } 
	std::cout << "ENSF time_steps_,dt_ " << time_steps_ << ' ' <<
		dt_ << std::endl;
    }

    double g_tau(double t) {
     return 1.0-t;
    }

     //cond_alpha
    double alpha_fun(double t) {
    
     return 1.0-(1.0-eps_alpha_)*t;

    }

    //cond_sigma_sq
    double sigma2_fun(double t) {

     return t+eps_alpha_*(1.0-t);

    }

    //f(t)
    double drift_fun(double t) {

      // drift_fun=d_(log_alpha)/dt
      // alpha_fun=1.0-(1.0-eps_alpha_)*t;
     double alpha_t = alpha_fun(t);
     double f_t = -(1.0-eps_alpha_) / alpha_t;
     return f_t;

    }

    double g_sq(double t) {

      //sigma2_fun \equiv cond_sigma_sq
     double d_sigma_sq_dt = 1.0;
      //drift_fun = -(1.0-eps_alpha_) / alpha_t;
     double g2 = d_sigma_sq_dt - 2.0*drift_fun(t)*sigma2_fun(t);
     return g2;

    }

    //g(t)
    double diffuse_fun(double t) {

     return std::sqrt(g_sq(t));

    }
 
    // Initialize ensemble around an initial state mean and covariance
    void initialize(
      torch::Tensor& x0, 
      const torch::Tensor& P0) {

      //P0=L_P0 * L_P0^*
     auto L_P0 = torch::linalg_cholesky(P0.to(device_));
     auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
     auto noise = torch::randn({N_, nx_},opts); 
      // Ensemble shape: [N, nx]
     ensemble_ = x0.to(device_).unsqueeze(0) + torch::matmul(noise, L_P0.t());
    }

    // Forecast (Predict) Step
    void predict(double alpha,int n) {
        // Propagate each ensemble member through the nonlinear dynamics
        // f_ expects [N, nx] and returns [N, nx]
        ensemble_ = f_(ensemble_,alpha,n);

        // Add process noise: w ~ N(0, Q)
        auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
        auto w = torch::matmul( torch::randn({N_, nx_},opts),L_Q_.t() );
        ensemble_ = ensemble_ + w;
    }

    void update(const torch::Tensor& z) {

     auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
     auto z_dev = z.to(device_); // [nz]

     auto xt=torch::randn({N_, nx_},opts);
     double t=1.0;
     for (int i=0;i<time_steps_;i++) {

	//observation noise is drawn from N(z,\Sigma_{k})
	//P(x)=(1/|\Sigma|^{d})exp(-(1/2)(h(x)-z)^{T}\Sigma^{-1}(h(x)-z))
	//log liklihood function
	//log P(x)=log(1/|\Sigma|^{d})-(1/2)(h(x)-z)^{T}\Sigma^{-1}(h(x)-z)
	//grad_x log(P(x))=grad_h log(P(x)) \frac{\partial h(x)}{\partial x}=
	//-(\Sigma^{-1}(h(x)-z))^{T}\frac{\partial h(x)}{\partial x}
      double alpha_t=alpha_fun(t);
      double sigma2_t = sigma2_fun(t);
      double diffuse = diffuse_fun(t);
      auto Z_score=h_(xt); //Z_score N_ x nz 
      auto J_score=hJac_(xt); //J_score dimensions: N_ x nz x nx
      auto y=Z_score-z_dev.unsqueeze(0); //y dimensions: N_ x nz
       //R_ is nz x nz
       //y.transpose(0,1) is nz x N_ (multiple RHS)
       //R^{-1}y.transpose is nz x N_
       //(R^{-1}y.transpose).transpose is N_ x nz
       //score_x is N_ x nz
      auto score_x=-torch::linalg_solve(R_,y.transpose(0,1)).transpose(0,1);
       //J_score.transpose(1,2) is N_ x nx x nz
       //score_x.unsqueeze(-1) is N_ x nz x 1
       //jacobian_score_x is N_ x nx
      auto jacobian_score_x=torch::matmul(J_score.transpose(1,2),
       score_x.unsqueeze(-1)).squeeze(-1); 
      double tau=g_tau(t);

       //jacobian_score_x is N_ x nx
      jacobian_score_x=diffuse*diffuse*tau*jacobian_score_x;

      auto xt_diff=diffuse*diffuse*(1.0/sigma2_t)*(xt-alpha_t*ensemble_);
      auto xt_drift=drift_fun(t)*xt;

       //jacobian_score_x is N_ x nx
      auto score_forcing=xt_drift+xt_diff-jacobian_score_x;
      auto random_walk=std::sqrt(dt_)*diffuse*torch::randn({N_,nx_},opts);
      auto xt_update=xt-dt_*score_forcing+random_walk;
      xt=xt_update;
   
      t=t-dt_;
     } //for (int i=0;i<time_steps_;i++) 

     ensemble_ = xt; // [N, nx]
    }

    void update_without_H(const torch::Tensor& z,double noise_sd) {

     auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device_);
     auto z_dev = z.to(device_); // [nz]

     auto xt=torch::randn({N_, nx_},opts);
     double t=1.0;
     for (int i=0;i<time_steps_;i++) {

	//observation noise is drawn from N(z,\Sigma_{k})
	//P(x)=(1/|\Sigma|^{d})exp(-(1/2)(h(x)-z)^{T}\Sigma^{-1}(h(x)-z))
	//log liklihood function
	//log P(x)=log(1/|\Sigma|^{d})-(1/2)(h(x)-z)^{T}\Sigma^{-1}(h(x)-z)
	//grad_x log(P(x))=grad_h log(P(x)) \frac{\partial h(x)}{\partial x}=
	//-(\Sigma^{-1}(h(x)-z))^{T}\frac{\partial h(x)}{\partial x}
      double alpha_t=alpha_fun(t);
      double sigma2_t = sigma2_fun(t);
      double diffuse = diffuse_fun(t); //std::sqrt(g_sq(t))  "singular" when t=1
      auto Z_score=xt; //Z_score N_ x nz 
      auto y=Z_score-z_dev.unsqueeze(0); //y dimensions: N_ x nz
       //R_ is nz x nz
       //y.transpose(0,1) is nz x N_ (multiple RHS)
       //R^{-1}y.transpose is nz x N_
       //(R^{-1}y.transpose).transpose is N_ x nz
       //score_x is N_ x nz
      auto score_x=-(1.0/(noise_sd*noise_sd))*y;
      double tau=g_tau(t);
      score_x=diffuse*diffuse*tau*score_x;

       //(1/sigma2_t) is "singular" when sigma2_t=0; i.e. t=0
      auto xt_diff=diffuse*diffuse*(1.0/sigma2_t)*(xt-alpha_t*ensemble_);
      auto xt_drift=drift_fun(t)*xt;

       //jacobian_score_x is N_ x nx
      auto score_forcing=xt_drift+xt_diff-score_x;
      auto random_walk=std::sqrt(dt_)*diffuse*torch::randn({N_,nx_},opts);
      auto xt_update=xt-dt_*score_forcing+random_walk;
      xt=xt_update;
   
      t=t-dt_;
     } //for (int i=0;i<time_steps_;i++) 

     ensemble_ = xt; // [N, nx]
    } //end subroutine update_without_H




    torch::Tensor get_mean() const {
        return ensemble_.mean(0);
    }

    torch::Tensor get_covariance() const {
        auto A_x = ensemble_ - ensemble_.mean(0, true);
        return torch::matmul(A_x.t(), A_x) / static_cast<double>(N_ - 1);
    }

private:
    double stiffness_parameter_;
    double r_time_steps_;
    int time_steps_;
    double dt_;
    double eps_alpha_;
    int N_, nx_, nz_;
    DynamicsFn f_;
    ObsFn h_;
    ObsJacFn hJac_;
    torch::Tensor Q_, R_, L_Q_, L_R_;
    torch::Tensor ensemble_;
    torch::Device device_;
};




// Computes KL(N(mu1, cov1) || N(mu2, cov2))
// mu1,cov1 is "truth"
// mu1, mu2: [batch_size, k]
// cov1, cov2: [batch_size, k, k] (must be symmetric positive-definite)
torch::Tensor kl_divergence_multivariate_gaussian(
    const torch::Tensor& mu1, const torch::Tensor& cov1,
    const torch::Tensor& mu2, const torch::Tensor& cov2) {
    
    int64_t k = mu1.size(-1);
    
    // Cholesky factors: cov = L * L^T
    auto L1 = torch::linalg_cholesky(cov1);
    auto L2 = torch::linalg_cholesky(cov2);
    
    // 1. Log determinant ratio: ln(|cov2| / |cov1|) = 2 * sum(log(diag(L2))) - 2 * sum(log(diag(L1)))
    auto logdet1 = 2.0 * L1.diagonal(0, -2, -1).log().sum(-1);
    auto logdet2 = 2.0 * L2.diagonal(0, -2, -1).log().sum(-1);
    auto logdet_ratio = logdet2 - logdet1;
    
    // 2. Trace term: tr(cov2^-1 * cov1) = || L2^-1 * L1 ||_F^2
    // torch::linalg_solve_triangular solves L2 * X=L1  for X
    auto L2_inv_L1 = torch::linalg_solve_triangular(L2, L1, /*upper=*/false);
    auto trace_term = L2_inv_L1.pow(2).sum({-2, -1});
    
    // 3. Quadratic term: (mu2 - mu1)^T * cov2^-1 * (mu2 - mu1) = || L2^-1 * (mu2 - mu1) ||_2^2
    auto diff = (mu2 - mu1).unsqueeze(-1); // [batch_size, k, 1]
    auto L2_inv_diff = torch::linalg_solve_triangular(L2, diff,/*upper=*/false);
    auto quad_term = L2_inv_diff.pow(2).sum({-2, -1});
    
    return 0.5 * (trace_term + quad_term - k + logdet_ratio);
}



int main() {
    torch::manual_seed(42);
    torch::NoGradGuard no_grad; // Disable autograd overhead for standard filtering

    // Select GPU if available
    torch::Device device(torch::cuda::is_available() ? torch::kCUDA : torch::kCPU);
    std::cout << "Running KF,EnSF,EnKF on: " << 
      (device.is_cuda() ? "CUDA" : "CPU") << "\n\n";

    const int N_realization=50;
    const int N = 200;   // Ensemble size
    const int Nx = 32;    // State dimension
    const int Nz = Nx;    // Observation dimension (position only)
    int Nt=32;
    double L = 2.0;      // Domain length [0, L]
    double dx = L / (Nx - 1);       // Spatial step size (finite diff)
    double c = 1.0;                // Wave propagation speed
    double T = 1.0;        // Total simulation time
    double Nt_double=Nt;
    double dt = T/Nt_double;
    // Verify CFL condition
    double cfl = c * (dt / dx);
    std::cout << "CFL Number: " << cfl << " (Must be <= 1.0 for stability)" << std::endl;
    if (cfl > 1.0) {
        std::cerr << "Warning: CFL condition violated! Simulation may become unstable." << std::endl;
    }

    double alpha = c * dt / dx;

    // --- Grid and Initial Conditions ---
    auto x = torch::linspace(-0.5*L, 0.5*L, Nx, torch::kFloat64).to(device);
    auto x_shift = 
	torch::linspace(-0.5*L-c*T,0.5*L-c*T,Nx,torch::kFloat64).to(device);

    // Nonlinear/Linear batch dynamics model: x_{k+1} = f(x_k, dt)
    auto dynamics_model = [](
      torch::Tensor& u, 
      double alpha,
      int n) {

     auto u_next = u.clone();

     // Ensemble shape: [N, nx]
     u_next=(1.0-alpha)*u+alpha*torch::roll(u,-1,1); //shift up by 1
     u.copy_(u_next);
     return u_next;
    };

    // Observation model: z_k = h(x_k) -> observes [x, y]
    auto obs_model = [](torch::Tensor& x) {
     auto x_obs = x.clone();
     return x_obs;
    };

     //dimensions: N_ x nz x nx
    auto obs_Jac_model = [](torch::Tensor& x) {

     torch::IntArrayRef shape=x.sizes();
     int64_t N=shape[0];
     int64_t nz=shape[1];
     int64_t nx=shape[1];
     auto x_obs_Jac=
	  torch::eye(nx,x.options()).unsqueeze(0).expand({N,nz,nx});
     return x_obs_Jac;
    };

    double noise_variance=0.01;
    double noise_sd=std::sqrt(noise_variance);

    double process_noise_variance=0.01;
    double process_noise_sd=std::sqrt(process_noise_variance);

    auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device);

    // Noise covariances
    auto Q = torch::eye(Nx,opts) * process_noise_variance; // Process noise
    auto R = torch::eye(Nz,opts) * noise_variance; // Measurement noise

    auto H = torch::eye(Nz,opts);
    auto F = torch::eye(Nx,opts);
    for (int i=0;i<Nx;i++) {
     F.index_put_({i,i},1.0-alpha);
     if (i==0) {
      F.index_put_({i,Nx-2},alpha);
     } else {
      F.index_put_({i,i-1},alpha);
     }
    }

    auto P0=torch::eye(Nx, opts)*process_noise_variance; //P0 noise
    auto u0 = torch::sin(2.0 * M_PI * x / L);

    KalmanFilter kf(Nx, Nz, F,H, 
		Q, R, P0, u0, device);

    EnsembleKalmanFilter enkf(N, Nx, Nz, dynamics_model, obs_model, 
		Q, R, device);

    double eps_alpha=0.05;
    double stiffness_parameter=(1.0/(eps_alpha*noise_variance));

    EnsembleScoreFilter ensf(stiffness_parameter,eps_alpha,
      N, Nx, Nz, 
      dynamics_model, obs_model, obs_Jac_model,
      Q, R, device);

    auto cov_kf_previous=kf.get_covariance();
    auto mean_kf_previous=u0;

    torch::Tensor outer_ensemble = torch::zeros({N_realization,Nx},opts);
    torch::Tensor outer_ensemble_kf = torch::zeros({N_realization,Nx},opts);

    double L2_error_KF=0.0;
    double Linf_error_KF=0.0;
    double L2_error_ENKF=0.0;
    double Linf_error_ENKF=0.0;
    double L2_error_ENSF=0.0;
    double Linf_error_ENSF=0.0;

    for (int i_outer=0;i_outer<N_realization;i_outer++) {

     auto u_true = torch::sin(2.0 * M_PI * x / L);
     auto u_true_noise = u_true+
      torch::randn({Nx},opts)*process_noise_sd;  // u0 noise
     auto z = torch::matmul(H, u_true_noise);
     z = z + torch::randn({Nz},opts)*noise_sd;

     auto u0_guess=u_true;
     enkf.initialize(u0_guess, P0);
     ensf.initialize(u0_guess, P0);
     kf.initialize(u_true_noise, P0);

     // Run simulation loop
     for (int n = 0; n < Nt; ++n) {

      auto opts=torch::TensorOptions().dtype(torch::kFloat64).device(device);

      u_true = torch::matmul(F, u_true);
      u_true_noise = torch::matmul(F, u_true_noise)+
       torch::randn({Nx},opts)*process_noise_sd;
      auto z = torch::matmul(H, u_true_noise);
      auto z_enkf = torch::matmul(H, u_true_noise);
      z = z + torch::randn({Nz},opts)*noise_sd;

      enkf.predict(alpha,n);
      enkf.update(z_enkf);

      ensf.predict(alpha,n);
//    ensf.update(z_enkf);
      ensf.update_without_H(z_enkf,noise_sd);

      auto truth = u_true.cpu();
      double cur_time=(n+1)*dt;
      auto x_shift_inner = 
	torch::linspace(-0.5*L-c*cur_time,0.5*L-c*cur_time, 
			Nx,torch::kFloat64).to(device);
      auto u_exact=torch::sin(2.0 * M_PI * x_shift_inner / L);
      auto abs_error_truth=u_exact-truth;
      auto abs_error_norm_truth = torch::mean(torch::square(abs_error_truth));
      abs_error_norm_truth=torch::sqrt(abs_error_norm_truth);
      std::cout << "n " << n 
            << " | abs_error_norm_truth: " << abs_error_norm_truth << '\n';


      auto u_pred_kf=kf.predict(alpha,n);
      auto est_kf=kf.update(z);

      auto est_cov_kf=kf.get_covariance();
      auto est_cov_kf_PQ=kf.get_covariancePQ();

      auto abs_error_kf=est_kf.cpu()-u_true_noise.cpu();
      auto abs_error_norm_kf = torch::mean(torch::square(abs_error_kf));
      abs_error_norm_kf=torch::sqrt(abs_error_norm_kf);
      std::cout << "n " << n 
            << " | abs_error_norm_kf: " << abs_error_norm_kf << '\n';


      auto est_enkf = enkf.get_mean().cpu();
      auto est_enkf_cov=enkf.get_covariance().cpu();
      auto abs_enkf_error=est_enkf-u_true_noise.cpu();
      auto abs_error_norm_enkf = torch::mean(torch::square(abs_enkf_error));
      abs_error_norm_enkf=torch::sqrt(abs_error_norm_enkf);

      std::cout << "n " << n 
            << " | abs_error_norm_enkf: " << abs_error_norm_enkf << '\n';

      auto est_ensf = ensf.get_mean().cpu();
      auto est_ensf_cov=ensf.get_covariance().cpu();
      auto abs_ensf_error=est_ensf-u_true_noise.cpu();
      auto abs_error_norm_ensf = torch::mean(torch::square(abs_ensf_error));
      abs_error_norm_ensf=torch::sqrt(abs_error_norm_ensf);

      std::cout << "n " << n 
            << " | abs_error_norm_ensf: " << abs_error_norm_ensf << '\n';




      if (N>Nx) {
       auto kl_div_kf_enkf=kl_divergence_multivariate_gaussian(
        est_kf.cpu(),est_cov_kf.cpu(),est_enkf,est_enkf_cov);
       std::cout << "n " << n 
            << " | kl_div_kf_enkf: " << kl_div_kf_enkf << '\n';

       auto kl_div_kf_ensf=kl_divergence_multivariate_gaussian(
        est_kf.cpu(),est_cov_kf.cpu(),est_ensf,est_ensf_cov);
       std::cout << "n " << n 
            << " | kl_div_kf_ensf: " << kl_div_kf_ensf << '\n';
      }

      if (n==Nt-1) {
       std::cout << "i_outer= " << i_outer << '\n';

       double local_error=abs_error_norm_kf.item<double>();

       L2_error_KF=L2_error_KF+local_error*local_error;
       if (local_error>Linf_error_KF)
        Linf_error_KF=local_error;

       local_error=abs_error_norm_enkf.item<double>();

       L2_error_ENKF=L2_error_ENKF+local_error*local_error;
       if (local_error>Linf_error_ENKF)
        Linf_error_ENKF=local_error;

       local_error=abs_error_norm_ensf.item<double>();

       L2_error_ENSF=L2_error_ENSF+local_error*local_error;
       if (local_error>Linf_error_ENSF)
        Linf_error_ENSF=local_error;

       outer_ensemble.index_put_({i_outer},u_true_noise);
       outer_ensemble_kf.index_put_({i_outer},est_kf);

       if (i_outer>0) {
        auto kl_div_sanity1=kl_divergence_multivariate_gaussian(
          mean_kf_previous.cpu(),cov_kf_previous.cpu(),
          est_kf.cpu(),est_cov_kf.cpu());

        std::cout << "kl_div_sanity1= " << kl_div_sanity1 << '\n';

        auto kl_div_sanity2=kl_divergence_multivariate_gaussian(
          est_kf.cpu(),cov_kf_previous.cpu(),
          est_kf.cpu(),est_cov_kf.cpu());

        std::cout << "kl_div_sanity2= " << kl_div_sanity2 << '\n';

        auto abs_error_sanity=mean_kf_previous.cpu()-est_kf.cpu();
        auto abs_error_sanity_norm = 
	  torch::mean(torch::square(abs_error_sanity));
        abs_error_sanity_norm=torch::sqrt(abs_error_sanity_norm);

        std::cout << "abs_error_sanity_norm: " << abs_error_sanity_norm <<'\n';
       }
       mean_kf_previous=est_kf;
       cov_kf_previous=est_cov_kf;

       if (i_outer==N_realization-1) {

        auto outer_mean=outer_ensemble.mean(0);

        //auto A_x = outer_ensemble - outer_ensemble.mean(0, true);
        //auto outer_cov=torch::matmul(A_x.t(), A_x) / 
        //static_cast<double>(N_realization - 1);
	auto outer_cov=torch::cov(outer_ensemble.t());
	
        if (N_realization>Nx) {

         auto outer_kl_div=kl_divergence_multivariate_gaussian(
           outer_mean.cpu(),outer_cov.cpu(),
           truth,est_cov_kf_PQ.cpu());

         std::cout << "outer_kl_div= " << outer_kl_div << '\n';

	 if (1==1) {
 	  std::cout << "outer_cov\n";
	  std::cout << outer_cov << std::endl;
 	  std::cout << "est_cov_kf_PQ\n";
	  std::cout << est_cov_kf_PQ << std::endl;
	 }

         auto abs_error_outer=outer_mean.cpu()-truth;
         auto abs_error_outer_norm = 
	  torch::mean(torch::square(abs_error_outer));
         abs_error_outer_norm=torch::sqrt(abs_error_outer_norm);

         std::cout << "abs_error_outer_norm:" << abs_error_outer_norm <<'\n';

         auto outer_mean_kf=outer_ensemble_kf.mean(0);

         //auto A_x_kf = outer_ensemble_kf - outer_ensemble_kf.mean(0, true);
         //auto outer_cov_kf=torch::matmul(A_x_kf.t(), A_x_kf) / 
         //static_cast<double>(N_realization - 1);
	 auto outer_cov_kf=torch::cov(outer_ensemble_kf.t());

         auto outer_kl_div_kf=kl_divergence_multivariate_gaussian(
           outer_mean.cpu(),outer_cov.cpu(),
           outer_mean_kf.cpu(),outer_cov_kf.cpu());

         std::cout << "outer_kl_div_kf= " << outer_kl_div_kf << '\n';

         auto abs_error_outer_kf=outer_mean_kf.cpu()-truth;
         auto abs_error_outer_norm_kf = 
  	    torch::mean(torch::square(abs_error_outer_kf));
         abs_error_outer_norm_kf=torch::sqrt(abs_error_outer_norm_kf);

         std::cout << "abs_error_outer_norm_kf:" << 
		 abs_error_outer_norm_kf <<'\n';

        } // if (N_realization>Nx) {
	  
	std::cout << "Linf_error_KF= " << Linf_error_KF << '\n';
	std::cout << "Linf_error_ENKF= " << Linf_error_ENKF << '\n';
	std::cout << "Linf_error_ENSF= " << Linf_error_ENSF << '\n';
	L2_error_KF=std::sqrt(L2_error_KF/N_realization);
	L2_error_ENKF=std::sqrt(L2_error_ENKF/N_realization);
	L2_error_ENSF=std::sqrt(L2_error_ENSF/N_realization);
	std::cout << "L2_error_KF= " << L2_error_KF << '\n';
	std::cout << "L2_error_ENKF= " << L2_error_ENKF << '\n';
	std::cout << "L2_error_ENSF= " << L2_error_ENSF << '\n';

       } //i_outer==N_realization-1

      } //n==Nt-1

     } // for (int n = 0; n < Nt; ++n) 

    } //for (int i_outer=0;i_outer<N_realization;i_outer++) 

    return 0;
}

