##Copied from gpme repo##
##More edits adapted from Ai-Lun's code##

##Updated functions with generated quantity for two gp
functions {
  vector gp_pred_rng(array[] real x2,
                     vector y1, array[] real x1,
                     vector mu, real alpha, real rho,
                     real sigma, real delta) {
    int N1 = rows(y1);
    int N2 = size(x2);
    vector[N2] f2;
    {
      matrix[N1, N1] K =   gp_exp_quad_cov(x1, alpha, rho)
                         + diag_matrix(rep_vector(square(sigma), N1));
      matrix[N1, N1] L_K = cholesky_decompose(K);

      vector[N1] L_K_div_y1 = mdivide_left_tri_low(L_K, y1 - mu);
      vector[N1] K_div_y1 = mdivide_right_tri_low(L_K_div_y1', L_K)';
      matrix[N1, N2] k_x1_x2 =   gp_exp_quad_cov(x1, x2, alpha, rho);
      vector[N2] f2_mu = mu + (k_x1_x2' * K_div_y1);
      matrix[N1, N2] v_pred = mdivide_left_tri_low(L_K, k_x1_x2);
      matrix[N2, N2] cov_f2 =   gp_exp_quad_cov(x2, alpha, rho)
                              - v_pred' * v_pred
                              + diag_matrix(rep_vector(delta, N2));
      f2 = multi_normal_rng(f2_mu, cov_f2);
    }
    return f2;
  }

  vector gp2_pred_rng(array[] real x2,
                      vector y1, array[] real x1,
                      vector mu,
                      real alpha1, real rho1,
                      real alpha2, real rho2,
                      real sigma, real delta) {
    int N1 = rows(y1);
    int N2 = size(x2);
    vector[N2] f2;
    {
      matrix[N1, N1] K =   gp_exp_quad_cov(x1, alpha1, rho1)
                         + gp_exp_quad_cov(x1, alpha2, rho2)
                         + diag_matrix(rep_vector(square(sigma), N1));
      matrix[N1, N1] L_K = cholesky_decompose(K);

      vector[N1] L_K_div_y1 = mdivide_left_tri_low(L_K, y1 - mu);
      vector[N1] K_div_y1 = mdivide_right_tri_low(L_K_div_y1', L_K)';
      matrix[N1, N2] k_x1_x2 =   gp_exp_quad_cov(x1, x2, alpha1, rho1)
                               + gp_exp_quad_cov(x1, x2, alpha2, rho2);
      vector[N2] f2_mu = mu + (k_x1_x2' * K_div_y1);
      matrix[N1, N2] v_pred = mdivide_left_tri_low(L_K, k_x1_x2);
      matrix[N2, N2] cov_f2 =   gp_exp_quad_cov(x2, alpha1, rho1)
                              + gp_exp_quad_cov(x2, alpha2, rho2)
                              - v_pred' * v_pred
                              + diag_matrix(rep_vector(delta, N2));
      f2 = multi_normal_rng(f2_mu, cov_f2);
    }
    return f2;
  }
}

data {
  int<lower=1> N_tree; //Number of individual trees
  int<lower=1> N_site; // Number of sites
  int<lower=1> N_obs; //Number of total observation
  int<lower=1> N_all_year_obs;
  
  array[N_tree] int<lower=1, upper=N_site> site_idx; //index for stand of each tree
  
  vector[N_obs] gdd_obs;
  vector[N_obs] wp_obs;
  vector[N_obs] vpd_obs;
  
  array[N_tree] int<lower=1> start; //use for subset each individual
  array[N_tree] int<lower=1> end;
  
  array[N_tree] int<lower=1, upper=N_obs> N_obs_tree; # Number of observations per Tree
  array[N_all_year_obs] int all_year_obs; # List of all years Used
  
  # Year and rw observations
  real year_obs[N_obs]; 
  vector[N_obs] log_rw_obs;
}

parameters {
  real alpha; //global mean
  real <lower=0> sigma_site;
  vector[N_site] alpha_raw;
  real beta_gdd;
  real beta_vpd;
  real beta_wp;

  real<lower=0> rho_short;
  real<lower=rho_short> rho_long;
  real<lower=0> gamma_short;
  real<lower=0> gamma_long;
  real<lower=0> sigma;
}

transformed parameters{
  vector[N_site] alpha_site = sigma_site * alpha_raw;
  vector[N_obs] y_clim;
  for (i in 1:N_tree){
    y_clim[start[i]:end[i]] = alpha + alpha_site[site_idx[i]]
                            + beta_gdd * (gdd_obs[start[i]:end[i]] - 1000)/500 + 
                            + beta_wp * (wp_obs[start[i]:end[i]] - 1000)/500 + beta_vpd * (vpd_obs[start[i]:end[i]] - 5);
  }
}

model {
  alpha ~ normal(0.5, 0.5);
  sigma_site ~ normal (0, 0.5);
  alpha_raw ~ std_normal();
  beta_gdd ~ normal(0, 0.5);
  beta_wp ~ normal(0, 0.5);
  beta_vpd ~ normal(0, 0.5);
  gamma_short ~ normal(0, 1);
  gamma_long ~ normal(0, 1);
  rho_short ~ normal(5, 2);
  rho_long ~ normal(100,50);
  sigma ~ normal(0, 0.5);
  
# Compute the covariance matrix across all years
  matrix[N_all_year_obs, N_all_year_obs] cov = gp_exp_quad_cov(all_year_obs, gamma_short, rho_short) + gp_exp_quad_cov(all_year_obs, gamma_long, rho_long) + diag_matrix(rep_vector(square(sigma), N_all_year_obs));
  matrix[N_all_year_obs, N_all_year_obs] L_cov = cholesky_decompose(cov);
  
 # Subset L_cov for each tree
  for (i in 1:N_tree){
    matrix[N_obs_tree[i], N_obs_tree[i]] L_cov_tree = block(L_cov, 1, 1, N_obs_tree[i], N_obs_tree[i]);
    log_rw_obs[start[i]:end[i]] ~ multi_normal_cholesky(y_clim[start[i]:end[i]], L_cov_tree);
  }
}

generated quantities {
  vector[N_obs] f;
  array[N_obs] real log_rw_pred;
  
  for (i in 1:N_tree){
    f[start[i]:end[i]] = gp2_pred_rng(year_obs[start[i]:end[i]], log_rw_obs[start[i]:end[i]], year_obs[start[i]:end[i]], y_clim[start[i]:end[i]], gamma_short, rho_short, gamma_long, rho_long, sigma, 1e-10);
  
    log_rw_pred[start[i]:end[i]] = normal_rng(f[start[i]:end[i]], sigma);
    
  }
}
