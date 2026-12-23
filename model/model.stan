data {
    int<lower=0> N;                // num of sample size
    int<lower=1> O;                // num of MRI operators
    int<lower=1> C;                // num of Imaging conditions
    array[N] int<lower=1, upper=O> Idx_operator;  // indices of MRI operators
    array[N] int<lower=1, upper=C> Idx_condition; // indices of imaging conditions
    matrix[O,O] X;        // design matrix
    array[N] vector[2] Y; // standardized windowing parameters, in the order WL, WW
}

parameters {
    vector[O] beta_WW;
    vector[O] beta_WL;
    matrix[C,O] r_WW;
    matrix[C,O] r_WL;
    vector<lower=0>[C] sigma_r_WW; // one per imaging condition
    vector<lower=0>[C] sigma_r_WL; // one per imaging condition
    array[O] vector<lower=0>[2] sigma_vec; // one per MRI operator (WL, WW)
    array[O] cholesky_factor_corr[2] corr_chol;
}

transformed parameters {
    matrix[C,O] mu_WW;
    matrix[C,O] mu_WL;
    array[C,O] vector[2] mu; // WL, WW
    array[O] cholesky_factor_cov[2] cov_chol;

    for (o in 1:O)
        cov_chol[o] = diag_pre_multiply(sigma_vec[o], corr_chol[o]);

    for (c in 1:C) {
        for (o in 1:O) {
            mu_WW[c,o] = dot_product(X[o], beta_WW) + r_WW[c,o];
            mu_WL[c,o] = dot_product(X[o], beta_WL) + r_WL[c,o];
            mu[c,o] = [mu_WL[c,o], mu_WW[c,o]]';
        }
    }
}

model {
    // Prior distribution
    for (o in 1:O)
        target += lkj_corr_cholesky_lpdf(corr_chol[o] | 1);

    for (c in 1:C) {
        for (o in 1:O) {
            target += normal_lpdf(r_WW[c,o] | 0, sigma_r_WW[c]);
            target += normal_lpdf(r_WL[c,o] | 0, sigma_r_WL[c]);
        }
    }

    // Likelihood
    for (n in 1:N)
        target += multi_normal_cholesky_lpdf(Y[n] | mu[Idx_condition[n], Idx_operator[n]], cov_chol[Idx_operator[n]]);
}

generated quantities {
    array[O] matrix[2,2] corr;
    array[O] matrix[2,2] cov;
    array[N] vector[2] Y_pred;
    array[O,C] vector[2] Y_pred_operator;
    
    for (o in 1:O) {
        corr[o] = multiply_lower_tri_self_transpose(corr_chol[o]);
        cov[o] = multiply_lower_tri_self_transpose(cov_chol[o]);
    }

    for (n in 1:N) {
        Y_pred[n] = multi_normal_cholesky_rng(mu[Idx_condition[n], Idx_operator[n]], cov_chol[Idx_operator[n]]);
    }
    
    for (c in 1:C) {
        for (o in 1:O) {
            Y_pred_operator[o,c] = multi_normal_cholesky_rng(mu[c,o], cov_chol[o]);
        }
    }
}
