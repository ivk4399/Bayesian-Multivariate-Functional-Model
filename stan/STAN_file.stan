
data {
    int<lower=1> I;
    int<lower=1> N;
    int<lower=1> K;
    int<lower=1> J;
    int<lower=1> Time;
    int<lower=1> D;   // random latent dimensions, excluding intercept

    int<lower=1, upper=K> AU[N];
    int<lower=1, upper=J> E[N];
    int<lower=1, upper=I> ID[N];

    matrix[Time, N] Y_Curves;
    int<lower=0, upper=1> ASD[I];

    // compatibility with your R wrapper
    cov_matrix[D] I_D;
    vector[D] O_D;
    cov_matrix[D] I_D_4;
    cov_matrix[D] shrI_D;
    cov_matrix[Time] I_T;

    real alpha;
    real beta;
}

parameters {
    // Emotion- and AU-specific population mean latent scores
    matrix[D, K] ksi[J];

    // Emotion-by-AU regression matrices
    matrix[D, D] array_of_matrices[J, K];

    // Residual SDs
    real<lower=0> sigma_lambda;
    real<lower=0> sigma_y;

    // Random-walk SD for F
    real<lower=0> sd_F;

    // Standardized latent traits
    matrix[D, I] z_theta;

    // Loading matrix with intercept column
    // F[,1] = intercept function
    // F[,2:(D+1)] = latent loading functions
    matrix[Time, D + 1] F;

    // Observation-level random latent scores
    matrix[N, D] lambda_tilde;

    // Logistic regression coefficients
    real alpha0;
    vector[D] alpha_lr;
}

transformed parameters {
    array[I] vector[D] theta_i;
    matrix[Time, N] mu_matrix;

    matrix[Time, D] F_star;
    matrix[D, D] Gram_F;

    // Since theta_i ~ N(0, I), z_theta itself is theta
    for (i in 1:I) {
        theta_i[i] = z_theta[, i];
    }

    // Non-intercept loading matrix
    F_star = F[, 2:(D + 1)];

    // Gram matrix for orthonormality diagnostics/prior
    Gram_F = crossprod(F_star);

    // Mean curves
    for (n in 1:N) {
        mu_matrix[, n] =
            F[, 1] + F_star * to_vector(lambda_tilde[n, ]);
    }
}

model {
    // Priors for ksi
    for (j in 1:J) {
        for (k in 1:K) {
            ksi[j][, k] ~ multi_normal(O_D, I_D_4);
        }
    }

        
              // Non-Structured priors for regression matrices
         for (j in 1:J) {
              for (k in 1:K) {
                       to_vector(array_of_matrices[j, k]) ~ normal(0, 1.0);
                  }
                }



    // Standard normal prior: theta_i ~ MVN(0, I)
    to_vector(z_theta) ~ normal(0, 1);

    // Scale priors


    sigma_lambda~inv_gamma(alpha, beta);
     sigma_y~inv_gamma(alpha, beta);


    sd_F         ~ cauchy(0, 1);
    
    
    // Random-walk prior for F
    // Intercept column
    F[1, 1] ~ normal(0, 2);
    for (t in 2:Time) {
        F[t, 1] ~ normal(F[t - 1, 1], sd_F);
    }

    // Non-intercept loading columns
    for (d in 2:(D + 1)) {
        F[1, d] ~ normal(0, 1);
        for (t in 2:Time) {
            F[t, d] ~ normal(F[t - 1, d], sd_F);
        }
    }

    // Fixed soft orthonormalization penalty on F_star

    to_vector(Gram_F - diag_matrix(rep_vector(1.0, D))) ~ normal(0, 0.025);

    // Logistic regression priors
    alpha0   ~ normal(0, 2.5);
    alpha_lr ~ normal(0, 1.5);

    // Latent score model
    for (n in 1:N) {
        vector[D] mu_lambda_n;

        mu_lambda_n =
            ksi[E[n]][, AU[n]]
          + array_of_matrices[E[n], AU[n]] * theta_i[ID[n]];

        for (d in 1:D) {
            lambda_tilde[n, d] ~ normal(mu_lambda_n[d], sigma_lambda);
        }
    }

    // Observation model
    for (n in 1:N) {
        Y_Curves[, n] ~ normal(mu_matrix[, n], sigma_y);
    }

    // Joint logistic classifier
    for (i in 1:I) {
        ASD[i] ~ bernoulli_logit(alpha0 + dot_product(theta_i[i], alpha_lr));
    }
}

generated quantities {
    vector[I] logit_p_asd;
    vector[I] p_asd;
    int<lower=0, upper=1> ASD_rep[I];

    for (i in 1:I) {
        logit_p_asd[i] = alpha0 + dot_product(theta_i[i], alpha_lr);
        p_asd[i] = inv_logit(logit_p_asd[i]);
        ASD_rep[i] = bernoulli_rng(p_asd[i]);
    }
}
