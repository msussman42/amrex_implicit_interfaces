#include <torch/torch.h>
#include <iostream>
#include <vector>
#include <ATen/Parallel.h>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <stdexcept>

// Writes a 2D tensor [rows, cols] to a whitespace-delimited file
void save_tensor_for_gnuplot(const torch::Tensor& tensor, const std::string& filename) {
    // 1. Prepare tensor: detach, move to CPU, convert to float, make contiguous
    torch::Tensor t = tensor.detach().to(torch::kCPU).to(torch::kFloat32).contiguous();
    
    // Ensure 2D shape [N, D] (if 1D, treat as [N, 1])
    if (t.dim() == 1) {
        t = t.unsqueeze(1);
    } else if (t.dim() != 2) {
        throw std::runtime_error("Expected a 1D or 2D tensor.");
    }

    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filename);
    }

    // Optional: set precision for scientific/numerical accuracy
    file << std::scientific << std::setprecision(6);

    // 2. Use tensor accessor for fast, bounds-checked element access
    auto accessor = t.accessor<float, 2>();
    for (int64_t i = 0; i < accessor.size(0); ++i) {
        for (int64_t j = 0; j < accessor.size(1); ++j) {
            file << accessor[i][j] << (j + 1 < accessor.size(1) ? " " : "");
        }
        file << "\n";
    }
}




// Define a module with a variable number of layers
struct DynamicMLP : torch::nn::Module {

    torch::nn::Sequential network;

    DynamicMLP(const std::vector<int64_t>& layers) {
        for (size_t i = 0; i < layers.size() - 1; ++i) {
            // Add Linear Layer dynamically
            network->push_back(torch::nn::Linear(layers[i], layers[i+1]));
            
            // Add Tanh activation for hidden layers (important for higher-order derivatives)
            if (i < layers.size() - 2) {
                network->push_back(torch::nn::Functional(torch::tanh));
            }
        }
        register_module("network", network);
    }

    torch::Tensor forward(torch::Tensor x) {
        return network->forward(x);
    }
};

torch::Tensor piecewise_masked(const torch::Tensor& x) {
    // Match device and dtype of input x
    auto out = torch::empty_like(x);

    auto cond1 = (x < 0.0);
    auto cond2 = (x >= 0.0) & (x < 1.0);
    auto cond3 = (x >= 1.0);

    // Use index_put_ to preserve autograd compatibility
    out.index_put_({cond1}, 0.0);
    out.index_put_({cond2}, x.index({cond2}).pow(2));
    out.index_put_({cond3}, 2.0 * x.index({cond3}) - 1.0);

    return out;
}

int main() {

    // Set OpenMP and MKL environment variables programmatically (or set them in your shell before running)
    setenv("OMP_NUM_THREADS", "1", 1);
    setenv("MKL_NUM_THREADS", "1", 1);
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    setenv("VECLIB_MAXIMUM_THREADS", "1", 1);
    setenv("NUMEXPR_NUM_THREADS", "1", 1);

    // Set PyTorch / LibTorch thread counts
    at::set_num_threads(1);
    at::set_num_interop_threads(1); // Optional: controls inter-op parallelism

    torch::manual_seed(42);

    // Check for CUDA availability
    torch::Device device(torch::kCPU);
    if (torch::cuda::is_available()) {
     std::cout << "CUDA available! Training on GPU." << std::endl;
     device = torch::Device(torch::kCUDA);
    } else {
     std::cout << "Training on CPU.\n";
    }

    // Define network topology dynamically: [Input, Hidden1, Hidden2, Output]
    std::vector<int64_t> layer_config = {1, 8, 16, 8, 1};
    auto model = std::make_shared<DynamicMLP>(layer_config);
    model->to(device);

    // Optimizer
    torch::optim::Adam optimizer(model->parameters(), 
      torch::optim::AdamOptions(1e-3));

    int epochs=3000;
    int num_collocation=1000;
    double a=-1.0;
    double b=2.0;


    // Training Loop
    for (int epoch = 1; epoch <= epochs; ++epoch) {

        optimizer.zero_grad();

        auto x_interp = 
	  (b-a)*torch::rand({num_collocation, 1}) +a; 
//      x_interp.requires_grad_(true);

	auto u=model->forward(x_interp);
	auto u_expect=piecewise_masked(x_interp);

        auto interp_residual = u-u_expect;
        auto loss_interp = torch::mean(torch::square(interp_residual));

        loss_interp.backward();
        optimizer.step();

        // Print Progress
        if (epoch % 200 == 0) {
            std::cout << "Epoch: " << epoch 
                      << " | Loss: " << loss_interp.item<float>() 
                      << "]" << std::endl;
        }
    }// for (int epoch = 1; epoch <= epochs; ++epoch) 

    int num_test=2000;
    auto x_interp_test = 
      (b-a)*torch::rand({num_test, 1}) +a; 
    auto u_test = model->forward(x_interp_test);
    auto u_exact_test=piecewise_masked(x_interp_test);
    auto abs_error=u_test-u_exact_test;
    auto abs_error_norm = torch::mean(torch::square(abs_error));
    abs_error_norm=torch::sqrt(abs_error_norm);
	    
    std::cout << "\n Absolute error is " << abs_error_norm << '\n';

    torch::Tensor plot_test=torch::stack({x_interp_test,u_test},1);
    torch::Tensor plot_exact=torch::stack({x_interp_test,u_exact_test},1);

    torch::Tensor plot_test_2D=plot_test.select(-1,0);
    torch::Tensor plot_exact_2D=plot_exact.select(-1,0);

    torch::IntArrayRef shape=plot_test_2D.sizes();
    std::cout << "shape from plot_test_2D " << shape << std::endl;
    torch::IntArrayRef shape2=plot_exact_2D.sizes();
    std::cout << "shape from plot_exact_2D " << shape2 << std::endl;

    save_tensor_for_gnuplot(plot_test_2D,"plot_test.dat");
    save_tensor_for_gnuplot(plot_exact_2D,"plot_exact.dat");
    std::cout << "test data is in plot_test.dat\n";
    std::cout << "exact data is in plot_exact.dat\n";

    std::cout << "\nTraining Complete. Model is piecewise-informed!" << std::endl;
    return 0;

}

