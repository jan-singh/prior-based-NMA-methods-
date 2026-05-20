
# Background ####

# This script defines the Stan model files to incorporate external data into a network meta-analysis via different prior-based methods: (i) informative prior, (ii) informative prior with variance inflation, (iii) power prior, (iv) commensurate prior, (v) mixture prior.

# Separate models are defined for Binomial, Poisson, and Normal likelihoods. Random effects NMA model code is based on NICE TSD 2, appendix A, and David Phillippo's PhD thesis, p331-333.


# Define Stan programs as character strings ####



## Standard random effects NMA ####

# Network meta-analysis, random effects, Normal likelihood,
nmaReNormal <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  real            y[n_i];     // Mean (continuous) outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment no.
  int<lower = 1>  study[n_i]; // Study no.
  // Priors
  real<lower = 0> prior_sd_mu;     // For baseline response
  real<lower = 0> prior_sd_d;      // For pooled relative effects
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);    // Number of treatments
  int<lower = 1> n_s = max(study);  // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;       // Study-level baseline response
  vector[n_t - 1] d;    // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + d[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  d ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // Likelihood
  for (i in 1:n_i) y[i] ~ normal(theta[i], se[i]);
}
"
}

# Network meta-analysis, random effects, Binomial likelihood,
nmaReBinomial <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment no.
  int<lower = 1>  study[n_i]; // Study no.
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;           // Study-specific baseline response
  vector[n_t - 1] d;        // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma;     // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + d[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  d ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // Likelihood
  for (i in 1:n_i) target += binomial_lpmf(r[i] | n[i], theta[i]);
}
"
}

# Network meta-analysis, random effects, Poisson likelihood,
nmaRePoisson <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment no.
  int<lower = 1>  study[n_i]; // Study no.
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;           // Study-specific baseline response
  vector[n_t - 1] d;        // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma;     // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + d[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  d ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // Likelihood
  for (i in 1:n_i) target += poisson_lpmf(r[i] | theta[i]);
}
"
}


## Informative prior, Stage 1 ####

# Network meta-analysis, random effects, Normal likelihood, informative prior, Stage 1: NMA of non-RCT data
nmaReNormalIpStage1 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  real            y[n_i];     // Mean outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dNrs;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
  vector[n_t - 1] d_pred;    // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dNrs ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  d_pred ~ normal(dNrs, sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // non-RCT likelihood
  for (i in 1:n_i) y[i] ~ normal(theta[i], se[i]);
}"
}

# Network meta-analysis, random effects, Binomial likelihood, informative prior, Stage 1: NMA of non-RCT data
nmaReBinomialIpStage1 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dNrs;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
  vector[n_t - 1] d_pred;    // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dNrs ~ normal(0, prior_sd_d);
  d_pred ~ normal(dNrs, sigma);
  
  // non-RCT likelihood
  for (i in 1:n_i) target += binomial_lpmf(r[i] | n[i], theta[i]);
}"
}

# Network meta-analysis, random effects, Poisson likelihood, informative prior, Stage 1: NMA of non-RCT data
nmaRePoissonIpStage1 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dNrs;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
  vector[n_t - 1] d_pred;    // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dNrs ~ normal(0, prior_sd_d);
  d_pred ~ normal(dNrs, sigma);
  
  // non-RCT likelihood
  for (i in 1:n_i) target += poisson_lpmf(r[i] | theta[i]);
}"
}


## Informative prior, Stage 2 ####

# Network meta-analysis, random effects, Normal likelihood, informative prior, Stage 2: NMA of RCT data
nmaReNormalIpStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  real            y[n_i];     // Mean outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(dNrs, sd_dNrs); 
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i) y[i] ~ normal(theta[i], se[i]);
}
"
}

# Network meta-analysis, random effects, Binomial likelihood, informative prior, Stage 2: NMA of RCT data
nmaReBinomialIpStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(dNrs, sd_dNrs);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i) r[i] ~ binomial(n[i], theta[i]);
}
"
}

# Network meta-analysis, random effects, Poisson likelihood, informative prior, Stage 2: NMA of RCT data
nmaRePoissonIpStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(dNrs, sd_dNrs);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i) r[i] ~ poisson(theta[i]);
}
"
}

## Informative prior with variance inflation, Stage 2 ####

# Network meta-analysis, random effects, Normal likelihood, informative prior, variance inflation, Stage 2: NMA of RCT data
nmaReNormalIpViStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  real            y[n_i];     // Mean outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
  vector<lower = 0, upper = 1>[n_t - 1] w;        // Variance inflation term to down-weight non-RCT estimates within each treatment comparison
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(dNrs, sd_dNrs ./ w); 
  sigma ~ normal(0, prior_sd_sigma);
  
  w ~ uniform(0, 1);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i) y[i] ~ normal(theta[i], se[i]);
}
"
}

# Network meta-analysis, random effects, Binomial likelihood, informative prior, variance inflation, Stage 2: NMA of RCT data
nmaReBinomialIpViStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
  vector<lower = 0, upper = 1>[n_t - 1] w;        // Variance inflation term to down-weight non-RCT estimates within each treatment comparison
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(dNrs, sd_dNrs ./ w);
  sigma ~ normal(0, prior_sd_sigma);
  
  w ~ uniform(0, 1);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i) r[i] ~ binomial(n[i], theta[i]);
}
"
}

# Network meta-analysis, random effects, Poisson likelihood, informative prior, variance inflation, Stage 2: NMA of RCT data
nmaRePoissonIpViStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
  vector<lower = 0, upper = 1>[n_t - 1] w;        // Variance inflation term to down-weight non-RCT estimates within each treatment comparison
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(dNrs, sd_dNrs ./ w);
  sigma ~ normal(0, prior_sd_sigma);
  
  w ~ uniform(0, 1);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i) r[i] ~ poisson(theta[i]);
}
"
}



## Original power prior ####

# Network meta-analysis, random effects, Normal likelihood, (original) power prior
nmaReNormalPp <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  int<lower = 1> n_i_Rct; // Number of RCT data points
  // Data
  real            y[n_i];     // Mean outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Power parameter for downweighting non-RCT likelihood
  real<lower=0, upper=1> power;
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;    // Study baselines
  vector[n_t - 1] d; // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + d[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  d ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i_Rct) y[i] ~ normal(theta[i], se[i]);
  
  // non-RCT likelihood
  for (i in (n_i_Rct + 1):n_i) target += power * normal_lpdf(y[i] | theta[i], se[i]);
}
"
}


# Network meta-analysis, random effects, Binomial likelihood, (original) power prior
nmaReBinomialPp <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  int<lower = 1> n_i_Rct; // Number of RCT data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Power parameter for downweighting non-RCT likelihood
  real<lower=0, upper=1> power;
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;    // Study baselines
  vector[n_t - 1] d; // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + d[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  d ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i_Rct) r[i] ~ binomial(n[i], theta[i]);
  
  // non-RCT likelihood
  for (i in (n_i_Rct + 1):n_i) target += power * binomial_lpmf(r[i] | n[i], theta[i]);
}
"
}


# Network meta-analysis, random effects, Poisson likelihood, (original) power prior
nmaRePoissonPp <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  int<lower = 1> n_i_Rct; // Number of RCT data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Power parameter for downweighting non-RCT likelihood
  real<lower=0, upper=1> power;
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;    // Study baselines
  vector[n_t - 1] d; // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma; // Common between studies heterogeneity
  vector[n_delta] u_delta;  // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + d[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  d ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i_Rct) r[i] ~ poisson(theta[i]);
  
  // non-RCT likelihood
  for (i in (n_i_Rct + 1):n_i) target += power * poisson_lpmf(r[i] | theta[i]);
}
"
}


## Commensurate prior ####

# Network meta-analysis, random effects, Normal likelihood, commensurate prior
nmaReNormalCp <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  int<lower = 1> n_i_Rct; // Number of RCT data points
  // Data
  real            y[n_i];     // Mean outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                  // Study baselines
  vector[n_t - 1] dRct;            // Recoded basic treatment parameters (no d_1)
  vector[n_t - 1] dNrs;            // Recoded basic treatment parameters (no d_1)
  vector<lower = 0>[n_t - 1] tau;  // Commensurability parameters
  real <lower=0> sigma;            // Common between studies heterogeneity
  vector[n_delta] u_delta;         // Uncentered random effects
  vector[n_t - 1] d_pred;          // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // RCT linear predictor
  for (i in 1:n_i_Rct) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // non-RCT Linear predictor
  for (i in (n_i_Rct + 1):n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(d_pred, 1 ./ tau);
  dNrs ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  d_pred ~ normal(dNrs, sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // tau is constrained to be positive so this corresponds to a half-Normal prior
  tau ~ normal(0, 0.5);
  
  // RCT likelihood
  for (i in 1:n_i_Rct) y[i] ~ normal(theta[i], se[i]);
  
  // non-RCT likelihood
  for (i in (n_i_Rct + 1):n_i) y[i] ~ normal(theta[i], se[i]);
}
"
}

# Network meta-analysis, random effects, Binomial likelihood, commensurate prior
nmaReBinomialCp <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  int<lower = 1> n_i_Rct; // Number of RCT data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                  // Study baselines
  vector[n_t - 1] dRct;            // Recoded basic treatment parameters (no d_1)
  vector[n_t - 1] dNrs;            // Recoded basic treatment parameters (no d_1)
  vector<lower = 0>[n_t - 1] tau;  // Commensurability parameters
  real <lower=0> sigma;            // Common between studies heterogeneity
  vector[n_delta] u_delta;         // Uncentered random effects
  vector[n_t - 1] d_pred;          // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // RCT linear predictor
  for (i in 1:n_i_Rct) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // non-RCT Linear predictor
  for (i in (n_i_Rct + 1):n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(d_pred, 1 ./ tau);
  dNrs ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  d_pred ~ normal(dNrs, sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  tau ~ normal(0, 0.5);
  
  // RCT likelihood
  for (i in 1:n_i_Rct) r[i] ~ binomial(n[i], theta[i]);
  
  // non-RCT likelihood
  for (i in (n_i_Rct + 1):n_i) target += binomial_lpmf(r[i] | n[i], theta[i]);
}
"
}

# Network meta-analysis, random effects, Poisson likelihood, commensurate prior
nmaRePoissonCp <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  int<lower = 1> n_i_Rct; // Number of RCT data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                  // Study baselines
  vector[n_t - 1] dRct;            // Recoded basic treatment parameters (no d_1)
  vector[n_t - 1] dNrs;            // Recoded basic treatment parameters (no d_1)
  vector<lower = 0>[n_t - 1] tau;  // Commensurability parameters
  real <lower=0> sigma;            // Common between studies heterogeneity
  vector[n_delta] u_delta;         // Uncentered random effects
  vector[n_t - 1] d_pred;          // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // RCT linear predictor
  for (i in 1:n_i_Rct) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // non-RCT Linear predictor
  for (i in (n_i_Rct + 1):n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dRct ~ normal(d_pred, 1 ./ tau);
  dNrs ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  d_pred ~ normal(dNrs, sigma);
  
  // tau is constrained to be positive so this corresponds to a half-Normal prior
  tau ~ normal(0, 0.5);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // RCT likelihood
  for (i in 1:n_i_Rct) r[i] ~ poisson(theta[i]);
  
  // non-RCT likelihood
  for (i in (n_i_Rct + 1):n_i) target += poisson_lpmf(r[i] | theta[i]);
}
"
}


## Mixture prior, Stage 1 ####

# Network meta-analysis, random effects, Normal likelihood, mixture prior, Stage 1: NMA of non-RCT data
nmaReNormalMpStage1 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  real            y[n_i];     // Mean outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dNrs;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma;                           // Common between studies heterogeneity
  vector[n_delta] u_delta;                        // Uncentered random effects
  vector[n_t - 1] d_pred;    // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // non-RCT Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dNrs ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  d_pred ~ normal(dNrs, sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // non-RCT likelihood
  for (i in 1:n_i) y[i] ~ normal(theta[i], se[i]);
}"
}

# Network meta-analysis, random effects, Binomial likelihood, mixture prior, Stage 1: NMA of non-RCT data
nmaReBinomialMpStage1 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dNrs;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma;                           // Common between studies heterogeneity
  vector[n_delta] u_delta;                        // Uncentered random effects
  vector[n_t - 1] d_pred;    // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // non-RCT Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dNrs ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  d_pred ~ normal(dNrs, sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // non-RCT likelihood
  for (i in 1:n_i) target += binomial_lpmf(r[i] | n[i], theta[i]);
}"
}

# Network meta-analysis, random effects, Poisson likelihood, mixture prior, Stage 1: NMA of non-RCT data
nmaRePoissonMpStage1 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
}
transformed data {
  int<lower = 2> n_t = max(trt);   // Number of treatments
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dNrs;                           // Recoded basic treatment parameters (no d_1)
  real <lower=0> sigma;                           // Common between studies heterogeneity
  vector[n_delta] u_delta;                        // Uncentered random effects
  vector[n_t - 1] d_pred;    // Predictive basic treatment parameters (no d_1)
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // non-RCT Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dNrs[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  dNrs ~ normal(0, prior_sd_d);
  sigma ~ normal(0, prior_sd_sigma);
  d_pred ~ normal(dNrs, sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  // non-RCT likelihood
  for (i in 1:n_i) target += poisson_lpmf(r[i] | theta[i]);
}"
}


## Mixture prior, Stage 2 ####

# Network meta-analysis, random effects, Normal likelihood, mixture prior, Stage 2: NMA of RCT data
nmaReNormalMpStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  real            y[n_i];     // Mean outcome
  real<lower = 0> se[n_i];    // Standard error
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  vector<lower = 0, upper = 1>[n_t - 1] mixProb;  // Mixture probabilities
  real <lower=0> sigma;                           // Common between studies heterogeneity
  vector[n_delta] u_delta;                        // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // RCT Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Identity link
  theta = eta;
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  for (k in 1:(n_t - 1)) {
    target += log_mix(mixProb[k],
                      normal_lpdf(dRct[k] | dNrs[k], sd_dNrs[k]),
                      normal_lpdf(dRct[k] | 0, prior_sd_d));
    
    // We only want to assign a mixture prior on basic parameters for which we have prior estimates
    mixProb[k] ~ beta(1, 1);
  }
  
  // RCT likelihood
  for (i in 1:n_i) y[i] ~ normal(theta[i], se[i]);
}
"
}

# Network meta-analysis, random effects, Binomial likelihood, mixture prior, Stage 2: NMA of RCT data
nmaReBinomialMpStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  vector<lower = 0, upper = 1>[n_t - 1] mixProb;  // Mixture probabilities
  real <lower=0> sigma;                           // Common between studies heterogeneity
  vector[n_delta] u_delta;                        // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // RCT Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Logit link
  theta = inv_logit(eta);
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  for (k in 1:(n_t - 1)) {
    target += log_mix(mixProb[k],
                      normal_lpdf(dRct[k] | dNrs[k], sd_dNrs[k]),
                      normal_lpdf(dRct[k] | 0, prior_sd_d));
    
    // We only want to assign a mixture prior on basic parameters for which we have prior estimates
    mixProb[k] ~ beta(1, 1);
  }
  
  // RCT likelihood
  for (i in 1:n_i) r[i] ~ binomial(n[i], theta[i]);
}
"
}

# Network meta-analysis, random effects, Poisson likelihood, mixture prior, Stage 2: NMA of RCT data
nmaRePoissonMpStage2 <- function(){
  "functions {
    // Construct RE correlation matrix
    matrix Rho(int[] trt, int[] study, int n_i, int n_s) {
      int ddim[n_s];
      int s = 1;
      int arms = 0;
      
      for (i in 1:n_i) {
        if (trt[i] > 1) arms += 1;
        if (i < n_i && study[i] != study[i+1]) {
          ddim[s] = arms;
          arms = 0;
          s += 1;
        }
        if (i == n_i) ddim[s] = arms;
      }
      
      {
      int totdim = sum(ddim);
      matrix[totdim, totdim] R;
      int cumdim = 0;
      int d = 1;
      
      for(j in 1:totdim) {
        for(i in 1:totdim) {
          if (i == j) R[i, j] = 1;
          else if (j > cumdim && j <= cumdim + ddim[d] &&
                   i > cumdim && i <= cumdim + ddim[d])
          R[i, j] = 0.5;
          else R[i, j] = 0;
          
          if (i == totdim && j == cumdim + ddim[d]) {
            cumdim += ddim[d];
            d += 1;
          }
        }
      }
      return R;
      }
    }
    
    // Index random effects deltas for each data point
    int[] whichdelta(int[] trt, int n_i) {
      int des[n_i];
      int s = 1;
      for (i in 1:n_i) {
        if (trt[i] == 1) des[i] = 0;
        else {
          des[i] = s;
          s += 1;
        }
      }
      return des;
    }
    
    // Return the total number of random effects deltas
    int ndelta(int[] trt, int n_i) {
      int count = 0;
      for (i in 1:n_i) if (trt[i] > 1) count += 1;
      return count;
    }
  }
  data {
  // Constants
  int<lower = 2> n_i;     // Number of data points
  // Data
  int<lower = 0>  r[n_i];     // Number of responders
  int<lower = 1>  n[n_i];     // Number of participants
  int<lower = 1>  E[n_i];     // Exposure time
  int<lower = 1>  trt[n_i];   // Treatment code
  int<lower = 1>  study[n_i]; // Study
  
  // Priors
  real<lower = 0> prior_sd_mu;
  real<lower = 0> prior_sd_d;
  real<lower = 0> prior_sd_sigma;  // For between studies heterogeneity
  
  // Posterior basic parameter estimates from non-RCT NMA
  int<lower = 2> n_t;   // Number of treatments
  vector[n_t - 1] dNrs;
  vector<lower = 0>[n_t - 1] sd_dNrs;
}
transformed data {
  int<lower = 1> n_s = max(study); // Number of studies
  int<lower = 0> delta_design[n_i];
  int<lower = 1> n_delta = ndelta(trt, n_i);
  
  // RE MVN mean and correlations
  vector[n_delta] RE_mu = rep_vector(0, n_delta);
  // Cholesky decomposition of RE MVN correlations
  matrix[n_delta, n_delta] RE_L = cholesky_decompose(Rho(trt, study, n_i, n_s));
  
  // Which arms have RE deltas? Since we are using the reference treatment
  // parameterisation (rather than the baseline shift parameterisation), any arm
  // not on treatment 1 has a random effect
  delta_design = whichdelta(trt, n_i);
}
parameters {
  vector[n_s] mu;                                 // Study baselines
  vector[n_t - 1] dRct;                           // Recoded basic treatment parameters (no d_1)
  vector<lower = 0, upper = 1>[n_t - 1] mixProb;  // Mixture probabilities
  real <lower=0> sigma;                           // Common between studies heterogeneity
  vector[n_delta] u_delta;                        // Uncentered random effects
}
transformed parameters {
  vector[n_i] eta;
  vector[n_i] theta;
  vector[n_i] lambda;
  vector[n_delta] f_delta;
  
  // RE deltas
  f_delta = sigma * RE_L * u_delta;
  
  // RCT Linear predictor
  for (i in 1:n_i) {
    if (delta_design[i]) // Note: implies not treatment 1 arm
      eta[i] = mu[study[i]] + dRct[trt[i] - 1] + f_delta[delta_design[i]];
    else 
      eta[i] = mu[study[i]];
  }
  // Log link
  lambda = exp(eta);
  for (i in 1:n_i) theta[i] = lambda[i] * E[i];
}
model {
  // Priors
  mu ~ normal(0, prior_sd_mu);
  sigma ~ normal(0, prior_sd_sigma);
  
  // Random effects
  u_delta ~ normal(0, 1);
  
  for (k in 1:(n_t - 1)) {
    target += log_mix(mixProb[k],
                      normal_lpdf(dRct[k] | dNrs[k], sd_dNrs[k]),
                      normal_lpdf(dRct[k] | 0, prior_sd_d));
    
    // We only want to assign a mixture prior on basic parameters for which we have prior estimates
    mixProb[k] ~ beta(1, 1);
  }
  
  // RCT likelihood
  for (i in 1:n_i) r[i] ~ poisson(theta[i]);
}
"
}


# Create model directories ####

# This working directory will need to be changed when the models are implemented on a different machine.
workDir <- "Z:/My Documents/JSINGH/nihrDseFellowship2023/methodsReviewManuscript/priorMethodsReview2024/"

dir.create(paste0(workDir, "bin/stan/"), showWarnings = F)

# Standard random effects NMA
dir.create(paste0(workDir, "bin/stan/", "nmaReNormal"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomial"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoisson"), showWarnings = F)

# Informative prior, Stage 1
dir.create(paste0(workDir, "bin/stan/", "nmaReNormalIpStage1"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomialIpStage1"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoissonIpStage1"), showWarnings = F)

# Informative prior, Stage 2
dir.create(paste0(workDir, "bin/stan/", "nmaReNormalIpStage2"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomialIpStage2"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoissonIpStage2"), showWarnings = F)

# Informative prior with variance inflation, Stage 2
dir.create(paste0(workDir, "bin/stan/", "nmaReNormalIpViStage2"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomialIpViStage2"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoissonIpViStage2"), showWarnings = F)

# Original power prior
dir.create(paste0(workDir, "bin/stan/", "nmaReNormalPp"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomialPp"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoissonPp"), showWarnings = F)

# Commensurate prior
dir.create(paste0(workDir, "bin/stan/", "nmaReNormalCp"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomialCp"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoissonCp"), showWarnings = F)

# Mixture prior, Stage 1
dir.create(paste0(workDir, "bin/stan/", "nmaReNormalMpStage1"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomialMpStage1"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoissonMpStage1"), showWarnings = F)

# Mixture prior, Stage 2
dir.create(paste0(workDir, "bin/stan/", "nmaReNormalMpStage2"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaReBinomialMpStage2"), showWarnings = F)
dir.create(paste0(workDir, "bin/stan/", "nmaRePoissonMpStage2"), showWarnings = F)


# Write models as .stan files to directories ####

## Standard random effects NMA ####
sink(paste0(workDir, "bin/stan/", "nmaReNormal/", "nmaReNormal.stan"))
cat(nmaReNormal(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomial/", "nmaReBinomial.stan"))
cat(nmaReBinomial(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoisson/", "nmaRePoisson.stan"))
cat(nmaRePoisson(), sep = "\n")
sink()

## Informative prior, Stage 1 ####
sink(paste0(workDir, "bin/stan/", "nmaReNormalIpStage1/", "nmaReNormalIpStage1.stan"))
cat(nmaReNormalIpStage1(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomialIpStage1/", "nmaReBinomialIpStage1.stan"))
cat(nmaReBinomialIpStage1(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoissonIpStage1/", "nmaRePoissonIpStage1.stan"))
cat(nmaRePoissonIpStage1(), sep = "\n")
sink()

## Informative prior, Stage 2 ####
sink(paste0(workDir, "bin/stan/", "nmaReNormalIpStage2/", "nmaReNormalIpStage2.stan"))
cat(nmaReNormalIpStage2(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomialIpStage2/", "nmaReBinomialIpStage2.stan"))
cat(nmaReBinomialIpStage2(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoissonIpStage2/", "nmaRePoissonIpStage2.stan"))
cat(nmaRePoissonIpStage2(), sep = "\n")
sink()

## Informative prior with variance inflation, Stage 2 ####
sink(paste0(workDir, "bin/stan/", "nmaReNormalIpViStage2/", "nmaReNormalIpViStage2.stan"))
cat(nmaReNormalIpViStage2(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomialIpViStage2/", "nmaReBinomialIpViStage2.stan"))
cat(nmaReBinomialIpViStage2(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoissonIpViStage2/", "nmaRePoissonIpViStage2.stan"))
cat(nmaRePoissonIpViStage2(), sep = "\n")
sink()

## Original power prior ####

sink(paste0(workDir, "bin/stan/", "nmaReNormalPp/", "nmaReNormalPp.stan"))
cat(nmaReNormalPp(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomialPp/", "nmaReBinomialPp.stan"))
cat(nmaReBinomialPp(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoissonPp/", "nmaRePoissonPp.stan"))
cat(nmaRePoissonPp(), sep = "\n")
sink()


## Commensurate prior ####
sink(paste0(workDir, "bin/stan/", "nmaReNormalCp/", "nmaReNormalCp.stan"))
cat(nmaReNormalCp(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomialCp/", "nmaReBinomialCp.stan"))
cat(nmaReBinomialCp(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoissonCp/", "nmaRePoissonCp.stan"))
cat(nmaRePoissonCp(), sep = "\n")
sink()


## Mixture prior, Stage 1 ####
sink(paste0(workDir, "bin/stan/", "nmaReNormalMpStage1/", "nmaReNormalMpStage1.stan"))
cat(nmaReNormalMpStage1(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomialMpStage1/", "nmaReBinomialMpStage1.stan"))
cat(nmaReBinomialMpStage1(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoissonMpStage1/", "nmaRePoissonMpStage1.stan"))
cat(nmaRePoissonMpStage1(), sep = "\n")
sink()

## Mixture prior, Stage 2 ####
sink(paste0(workDir, "bin/stan/", "nmaReNormalMpStage2/", "nmaReNormalMpStage2.stan"))
cat(nmaReNormalMpStage2(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaReBinomialMpStage2/", "nmaReBinomialMpStage2.stan"))
cat(nmaReBinomialMpStage2(), sep = "\n")
sink()

sink(paste0(workDir, "bin/stan/", "nmaRePoissonMpStage2/", "nmaRePoissonMpStage2.stan"))
cat(nmaRePoissonMpStage2(), sep = "\n")
sink()
