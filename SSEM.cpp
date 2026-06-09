// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <Rmath.h>
#include <math.h>
using namespace Rcpp;
using namespace arma;

//[[Rcpp::export]]
double my_round(double x, int digits){
  int y = floor(pow(10,digits)*x);
  double z = y/pow(10,digits);
  return(z);
}

//[[Rcpp::export]]
double my_abs ( double x ) {
  if ( 0.0 <= x ) {
    return x;
  } 
  else {
    return ( -x );
  }
}


//[[Rcpp::export]]
arma::mat chol_deri ( arma::mat mat_in ) {
  
  int row_no = mat_in.n_rows ;
  mat output = mat_in ;
  for( int i=0; i<row_no; i++ ){
    for( int j=i; j<row_no; j++ ){
      if( i==j ){
        output(i,j) = 0.5*mat_in(i,j) ;
      }
      else {
        output(i,j) = 0.0 ;
      }
    }
  }
  
  return(output) ;
  
}

//[[Rcpp::export]]
double h_im_probitLink_fun (int m, arma::vec eta_i, arma::vec xi_i, arma::vec y_i, arma::vec x_i, arma::vec noL_y, arma::vec noL_x, arma::mat alpha_y, arma::mat beta_y, arma::mat alpha_x, arma::mat beta_x, arma::mat psi, arma::vec tau_m, arma::mat gamma_m, arma::mat phi_m, arma::vec mu_m, double prop_m){
  int py = y_i.size();
  int px = x_i.size();
  int k_eta = eta_i.size();
  int k_xi = xi_i.size();
  int noJ_x = beta_x.n_rows ;
  int noJ_y = beta_y.n_rows ;
  int noK_x = beta_x.n_cols ;
  int noK_y = beta_y.n_cols ;
  int noK_yx = noK_y + noK_x ;
  double pival = datum::pi ;
  mat psi_inv = inv(psi);
  mat phi_m_inv = inv(phi_m);
  double h_im_value = 0;
  
  //  y and link function part.
  for (int j=0; j<noJ_y; j++) {
    // 
      int obsy_ij = y_i(j) ; //  y_in starts from 1.
      
      double cond_mean = trace( beta_y.row(j)*eta_i ) ;
      double p_ij = 0.0 ;
      
      if( obsy_ij==1 ) {
        p_ij = R::pnorm( alpha_y(j,obsy_ij-1)-cond_mean, 0, 1, 1, 0 ) ;
      }
      else if ( obsy_ij==noL_y(j) ) {
        p_ij = 1.0 - R::pnorm( alpha_y(j,obsy_ij-1-1)-cond_mean, 0, 1, 1, 0 ) ;
      }
      else {
        p_ij = R::pnorm( alpha_y(j,obsy_ij-1)-cond_mean, 0, 1, 1, 0 ) - R::pnorm( alpha_y(j,obsy_ij-1-1)-cond_mean, 0, 1, 1, 0 ) ;
      }
      
      h_im_value = h_im_value + log(p_ij) ;
  }
  
  //  x and link function part.
  for (int j=0; j<noJ_x; j++) {
    
    int obsx_ij = x_i(j) ; //  x_in starts from 1.
    
    double cond_mean = trace( beta_x.row(j)*xi_i ) ;
    double p_ij = 0.0 ;
    
    if( obsx_ij==1 ) {
      p_ij = R::pnorm( alpha_x(j,obsx_ij-1)-cond_mean, 0, 1, 1, 0 ) ;
    }
    else if ( obsx_ij==noL_x(j) ) {
      p_ij = 1.0 - R::pnorm( alpha_x(j,obsx_ij-1-1)-cond_mean, 0, 1, 1, 0 ) ;
    }
    else {
      p_ij = R::pnorm( alpha_x(j,obsx_ij-1)-cond_mean, 0, 1, 1, 0 ) - R::pnorm( alpha_x(j,obsx_ij-1-1)-cond_mean, 0, 1, 1, 0 ) ;
    }
    
    h_im_value = h_im_value + log(p_ij) ;
  }
  
  h_im_value = h_im_value -0.5*k_eta*log(2*pival) - 0.5*log(det(psi)) - trace(0.5*trans(eta_i-tau_m-gamma_m*xi_i)*psi_inv*(eta_i-tau_m-gamma_m*xi_i));
  h_im_value = h_im_value -0.5*k_xi*log(2*pival) - 0.5*log(det(phi_m)) - trace(0.5*trans(mu_m-xi_i)*phi_m_inv*(mu_m-xi_i));
  h_im_value = h_im_value + log(prop_m);
  return(h_im_value);
}


//[[Rcpp::export]]
arma::vec h_im_grad_latent_probitLink_fun(int m, arma::vec eta_i, arma::vec xi_i, arma::vec y_i, arma::vec x_i, arma::vec noL_y, arma::vec noL_x, arma::mat alpha_y, arma::mat beta_y, arma::mat alpha_x, arma::mat beta_x, arma::mat psi, arma::vec tau_m, arma::mat gamma_m, arma::mat phi_m, arma::vec mu_m, double prop_m){
  int py = y_i.size();
  int px = x_i.size();
  int k_eta = eta_i.size();
  int k_xi = xi_i.size();
  int noJ_x = beta_x.n_rows ;
  int noJ_y = beta_y.n_rows ;
  int noK_x = beta_x.n_cols ;
  int noK_y = beta_y.n_cols ;
  int noK_yx = noK_y + noK_x ;
  double pival = datum::pi ;
  mat psi_inv = inv(psi);
  mat phi_m_inv = inv(phi_m);
  
  
  vec dh_deta_im = zeros<vec>( noK_y) ;
  
  //  Measurement model: y part
  for (int j=0; j<noJ_y; j++) {
    
    int obsy_ij = y_i(j) ; //  xin starts from 1.
    double cond_mean = trace( beta_y.row(j)*eta_i ) ;
    mat beta_y_j = trans(beta_y.row(j)) ;
    double ratio_b = 0.0 ;
    double ratio_s = 0.0 ;
    double alp_cond_mean_b = 0.0 ;
    double alp_cond_mean_s = 0.0 ;
    
    if( obsy_ij==1 ) {
      alp_cond_mean_b = alpha_y(j,obsy_ij-1) - cond_mean ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 ) /R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
      
    }
    else if ( obsy_ij==noL_y(j) ) {
      alp_cond_mean_s = alpha_y(j,obsy_ij-1-1) - cond_mean ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/( 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ) ;
      
    }
    else {
      alp_cond_mean_b = alpha_y(j,obsy_ij-1) - cond_mean ;
      alp_cond_mean_s = alpha_y(j,obsy_ij-1-1) - cond_mean ;
      
      double p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
      
    }
    
    dh_deta_im = dh_deta_im + ( ratio_s - ratio_b )*beta_y_j ;
    
  }
  
  dh_deta_im = dh_deta_im - psi_inv*(eta_i-tau_m-gamma_m*xi_i);
  
  
  //  Measurement model: x part
  vec dh_dxi_im = zeros<vec>( noK_x) ;
  for (int j=0; j<noJ_x; j++) {
    
    int obsx_ij = x_i(j) ; //  xin starts from 1.
    
    double cond_mean = trace( beta_x.row(j)*xi_i ) ;
    mat beta_x_j = trans(beta_x.row(j)) ;
    double ratio_b = 0.0 ;
    double ratio_s = 0.0 ;
    double alp_cond_mean_b = 0.0 ;
    double alp_cond_mean_s = 0.0 ;
    
    if( obsx_ij==1 ) {
      alp_cond_mean_b = alpha_x(j,obsx_ij-1) - cond_mean ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 ) /R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
      
    }
    else if ( obsx_ij==noL_x(j) ) {
      alp_cond_mean_s = alpha_x(j,obsx_ij-1-1) - cond_mean ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/( 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ) ;
      
    }
    else {
      alp_cond_mean_b = alpha_x(j,obsx_ij-1) - cond_mean ;
      alp_cond_mean_s = alpha_x(j,obsx_ij-1-1) - cond_mean ;
      
      double p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
      
    }
    
    dh_dxi_im = dh_dxi_im + ( ratio_s - ratio_b )*beta_x_j ;
    
  }
  
  dh_dxi_im = dh_dxi_im + trans(gamma_m)*psi_inv*(eta_i - tau_m - gamma_m*xi_i);
  
  dh_dxi_im = dh_dxi_im + phi_m_inv*(mu_m - xi_i);
  
  vec dh_dlatent_im = join_cols(dh_deta_im,dh_dxi_im);
  
  return(dh_dlatent_im);
}

//[[Rcpp::export]]
arma::mat h_im_Hess_latent_probitLink_fun(int m, arma::vec eta_i, arma::vec xi_i, arma::vec y_i, arma::vec x_i, arma::vec noL_y, arma::vec noL_x, arma::mat alpha_y, arma::mat beta_y, arma::mat alpha_x, arma::mat beta_x, arma::mat psi, arma::vec tau_m, arma::mat gamma_m, arma::mat phi_m, arma::vec mu_m, double prop_m){
  int py = y_i.size();
  int px = x_i.size();
  int k_eta = eta_i.size();
  int k_xi = xi_i.size();
  int noJ_x = beta_x.n_rows ;
  int noJ_y = beta_y.n_rows ;
  int noK_x = beta_x.n_cols ;
  int noK_y = beta_y.n_cols ;
  int noK_yx = noK_y + noK_x ;
  double pival = datum::pi ;
  mat psi_inv = inv(psi);
  mat phi_m_inv = inv(phi_m);
  
  mat hess_eta = zeros<mat>( noK_y, noK_y ) ;
  mat hess_xi = zeros<mat>( noK_x, noK_x ) ;
  mat hess_etaxi = psi_inv*gamma_m;
  
  //  Measurement model: y part
  for (int j=0; j<noJ_y; j++) {
    
    int obsy_ij = y_i(j) ; //  xin starts from 1.
    
    double cond_mean = trace( beta_y.row(j)*eta_i ) ;
    mat beta_y_j = trans(beta_y.row(j)) ;
    mat bbt = beta_y_j*trans(beta_y_j) ;
    double ratio_b = 0.0 ;
    double ratio_s = 0.0 ;
    double alp_cond_mean_b = 0.0 ;
    double alp_cond_mean_s = 0.0 ;
    double p_ij = 0.0 ;
    
    if( obsy_ij==1 ) {
      
      alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
      p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 ) /p_ij ;
      
    }
    else if ( obsy_ij==noL_y(j) ) {
      
      alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
      p_ij = 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
      
    }
    else {
      
      alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
      alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
      
      p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
      
    }
    
    hess_eta = hess_eta + ( alp_cond_mean_s*ratio_s - alp_cond_mean_b*ratio_b  - pow( ratio_s - ratio_b,2 ) )*bbt ;
    
    
  }
  
  hess_eta = hess_eta - psi_inv;
  
  //  Measurement model: x part
  for (int j=0; j<noJ_x; j++) {
    
    int obsx_ij = x_i(j) ; //  xin starts from 1.
    
    double cond_mean = trace( beta_x.row(j)*xi_i ) ;
    mat beta_x_j = trans(beta_x.row(j)) ;
    mat bbt = beta_x_j*trans(beta_x_j) ;
    double ratio_b = 0.0 ;
    double ratio_s = 0.0 ;
    double alp_cond_mean_b = 0.0 ;
    double alp_cond_mean_s = 0.0 ;
    double p_ij = 0.0 ;
    
    if( obsx_ij==1 ) {
      
      alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
      p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 ) / p_ij ;
      
    }
    else if ( obsx_ij==noL_x(j) ) {
      
      alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
      p_ij = 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
      
    }
    else {
      
      alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
      alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
      
      p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
      ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
      ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
      
    }
    
    hess_xi = hess_xi + ( alp_cond_mean_s*ratio_s - alp_cond_mean_b*ratio_b  - pow( ratio_s - ratio_b,2 ) )*bbt ;
    
    
  }
  
  hess_xi = hess_xi - trans(gamma_m)*psi_inv*gamma_m - phi_m_inv;
  
  mat hessian = join_cols(join_rows(hess_eta,hess_etaxi),join_rows(trans(hess_etaxi),hess_xi));
  
  for(int i=0;i<noK_yx-1;i++){
    for(int j=i+1;j<noK_yx;j++){
      hessian(i,j) = hessian(j,i);
    }
  }
  
  return(hessian);
}

//Update the mode for component m
// [[Rcpp::export]]
List UpdateEtaXiProbit_m_SPSEM(int m, arma::mat eta, arma::mat xi, arma::mat y, arma::mat x, arma::vec noL_y, arma::vec noL_x, arma::mat alpha_y, arma::mat beta_y, arma::mat alpha_x, arma::mat beta_x, arma::mat psi, arma::vec tau_m, arma::mat gamma_m, arma::mat phi_m, arma::vec mu_m, double prop_m, int maxit, double maxdif, double maxupd ) {
  int py = y.n_cols;
  int px = x.n_cols;
  int k_eta = eta.n_cols;
  int k_xi = xi.n_cols;
  int noJ_x = beta_x.n_rows ;
  int noJ_y = beta_y.n_rows ;
  int noK_x = beta_x.n_cols ;
  int noK_y = beta_y.n_cols ;
  int noK_yx = noK_y + noK_x ;
  double pival = datum::pi ;
  mat psi_inv = inv(psi);
  mat phi_m_inv = inv(phi_m);
  int ssn = x.n_rows ;
  
  //  Initiate objects
  mat latent_new = zeros<mat>(ssn,noK_yx) ;
  mat grad_latent_new = zeros<mat>(ssn,noK_yx) ;
  mat Hess_latent_new = zeros<mat>(ssn*noK_yx,noK_yx);
  mat stepdiff = zeros<mat>(ssn,3) ;
  
  for (int i=0; i<ssn; i++) {
    
    mat eta_i = trans( eta.row(i) ) ;
    mat xi_i = trans( xi.row(i) ) ;
    mat lat_old = join_cols(eta_i,xi_i) ;
    mat x_i = trans(x.row(i));
    mat y_i = trans(y.row(i));
    
    
    double fsdiff = 1.0;
    int fsiter = 1 ;
    
    while( fsiter<=maxit && fsdiff>maxdif ) {
      mat grad_latent = h_im_grad_latent_probitLink_fun(m, eta_i, xi_i, y_i, x_i, noL_y, noL_x, alpha_y, beta_y,alpha_x, beta_x, psi, tau_m, gamma_m, phi_m, mu_m, prop_m);
      //grad_new.row(i) = trans(grad_latent) ;
      mat Hess_latent = h_im_Hess_latent_probitLink_fun(m, eta_i, xi_i, y_i, x_i, noL_y, noL_x, alpha_y, beta_y,alpha_x, beta_x, psi, tau_m, gamma_m, phi_m, mu_m, prop_m);
      if( grad_latent.has_nan()==1 ){
        break ;
      }
      if( Hess_latent.has_nan()==1 ){
        Hess_latent = eye(noK_y+noK_x,noK_y+noK_x) ;
      }
      
      for(int i=0;i<noK_yx;i++){
        for(int j=i+1;j<noK_yx;j++){
          Hess_latent(i,j) = Hess_latent(j,i);
        }
      }
      
      mat change = -1.0*solve(Hess_latent, grad_latent) ;
      //  The change per iteration cannot be big. Otherwise, it will cause a problem.
      double max_change = my_abs(trace(max(change))) ;
      if( max_change<my_abs(trace(min(change))) ){
        max_change = my_abs(trace(min(change))) ;
      }
      if( max_change>maxupd ) {
        change = maxupd*change/max_change ;
      }
      
      mat lat_update = lat_old + change  ;
      fsdiff = my_abs(trace(max(change))) ;
      if( fsdiff<my_abs(trace(min(change))) ){
        fsdiff = my_abs(trace(min(change))) ;
      }
      
      lat_old = lat_update ;
      eta_i = lat_old.submat(0,0,noK_y-1,0) ;
      xi_i = lat_old.submat(noK_y,0,noK_y+noK_x-1,0) ;
      latent_new.row(i) = trans(lat_old) ;
      grad_latent_new.row(i) = trans(grad_latent);
      Hess_latent_new.submat(i*noK_yx,0,(i+1)*noK_yx-1,noK_yx-1) = Hess_latent;
      stepdiff(i,0) = fsiter ;
      stepdiff(i,1) = fsdiff ;
      fsiter ++ ;
    }
    
    mat Hess_latent = Hess_latent_new.submat(i*noK_yx,0,(i+1)*noK_yx-1,noK_yx-1);
    for(int i=0;i<noK_yx-1;i++){
      for(int j=i+1;j<noK_yx;j++){
        Hess_latent(i,j) = Hess_latent(j,i);
      }
    }
    
    
    
    vec eigval_hess = eig_sym( Hess_latent ) ;
    if( max(eigval_hess)<0.0 && fsiter<=maxit ){
      stepdiff(i,2) = 1.0 ; //  1.0 means that it converges to the local maximizer.
    } 
    
  }
  
  return Rcpp::List::create(
    Rcpp::Named("ConvergeCheck") = stepdiff,
    Rcpp::Named("est.mode") = latent_new,
    Rcpp::Named("grad_latent_new") = grad_latent_new,
    Rcpp::Named("Hess_latent_new") = Hess_latent_new
  ) ;
  
  return(py);
}

//[[Rcpp::export]]
List FindUniqComb_jlmrst_QISEM( arma::mat loadmat, int noJ_y, int noK_y){
  
  //  loadmat is a block diagonal matrix of beta.y and beta.x.
  int noK_yx = loadmat.n_cols ; //  Total number of columns
  int noJ_x = loadmat.n_rows - noJ_y ;
  
  //  First, we need to vectorize all unique combinations of (i1,i2,i3,i4) and of (i1,i2) into column matrices.
  mat uniq_comb_2 = zeros<mat>(noK_yx,noK_yx) ;
  mat uniq_comb_3 = zeros<mat>(1,4) ;
  int total_row_2 = 0 ;
  int total_row_3 = -1 ;
  for( int i1=0; i1<noK_yx; i1++ ){
    
    for( int i2=i1; i2<noK_yx; i2++ ){
      
      uniq_comb_2(i1,i2) = total_row_2 ;
      uniq_comb_2(i2,i1) = total_row_2 ;
      total_row_2 ++ ;
      
      for( int i3=i2; i3<noK_yx; i3++ ){
        
        //  Note that ONLY (eta,eta,eta), (eta, eta2, xi), (eta,xi,xi), and (xi,xi,xi) contain nonzero elements. So only these potential nonzero combinations will be kept.
        //  This is (eta,eta,eta).
        if( i1<noK_y && i2<noK_y && i3<noK_y ){
          
          mat tmp_mat_3 = zeros<mat>(1,4) ;
          tmp_mat_3(0,0) = i1 ;
          tmp_mat_3(0,1) = i2 ;
          tmp_mat_3(0,2) = i3 ;
          total_row_3 ++ ;
          tmp_mat_3(0,3) = total_row_3 ;
          uniq_comb_3 = join_cols( uniq_comb_3,tmp_mat_3 ) ;	
          
        }
        
        //  This is (eta, eta, xi)
        if( i1<noK_y && i2<noK_y && i3>=noK_y ){
          
          mat tmp_mat_3 = zeros<mat>(1,4) ;
          tmp_mat_3(0,0) = i1 ;
          tmp_mat_3(0,1) = i2 ;
          tmp_mat_3(0,2) = i3 ;
          total_row_3 ++ ;
          tmp_mat_3(0,3) = total_row_3 ;
          uniq_comb_3 = join_cols( uniq_comb_3,tmp_mat_3 ) ;	
          
        }
        
        //  This is (eta,xi,xi).
        if( i1<noK_y && i2>=noK_y && i3>=noK_y ){
          
          mat tmp_mat_3 = zeros<mat>(1,4) ;
          tmp_mat_3(0,0) = i1 ;
          tmp_mat_3(0,1) = i2 ;
          tmp_mat_3(0,2) = i3 ;
          total_row_3 ++ ;
          tmp_mat_3(0,3) = total_row_3 ;
          uniq_comb_3 = join_cols( uniq_comb_3,tmp_mat_3 ) ;	
          
        }
        
        //  This is (xi,xi,xi).
        if( i1>=noK_y && i2>=noK_y && i3>=noK_y ){
          
          mat tmp_mat_3 = zeros<mat>(1,4) ;
          tmp_mat_3(0,0) = i1 ;
          tmp_mat_3(0,1) = i2 ;
          tmp_mat_3(0,2) = i3 ;
          total_row_3 ++ ;
          tmp_mat_3(0,3) = total_row_3 ;
          uniq_comb_3 = join_cols( uniq_comb_3,tmp_mat_3 ) ;	
          
        }
        
      }
    }
  }
  //  The first row needs to be removed, because we use the first row to initiate the matrix.
  //    total_row_3 already starts from 0. So we need to have total_row_3+1 here!!!! Otherwise, the combination (noK_yx,noK_yx,noK_yx) will be missing.
  uniq_comb_3 = uniq_comb_3.submat( 1,0,total_row_3+1,3 ) ; 
  
  //  The term with the third order partial derivative is of the form (i1,i2,i3)*(i4,i5,i6)*[ (i1,i2)*(i3,i4)*(i5,i6) + (i1,i4)*(i2,i5)*(i3,i6) ]. So we will find the unique combinations first.
  //    All combinations will be indexed by a single number!
    //    At the same time, note that ONLY (eta,eta,eta), (eta2, eta2, xi), (eta,xi,xi), and (xi,xi,xi) contain nonzero elements. So only these potential nonzero combinations will be kept.
  mat uniq_index_3_4 = ones<mat>(1,5) ;  
  mat uniq_index_3_6 = ones<mat>(1,5) ;  
  mat freq_4 = ones<mat>(1,1) ;
  mat freq_6 = ones<mat>(1,1) ;
  for( int i1=0; i1<noK_yx; i1++ ){
    
    for( int i2=0; i2<noK_yx; i2++ ){
      
      for( int i3=0; i3<noK_yx; i3++ ){
        
        //  Sort i1,i2,i3 from smallest to largest. Then we don't need to consider (xi,eta,xi) and (xi,xi,eta).
        mat tmp_1 = zeros<mat>(1,3) ;
        tmp_1(0,0) = i1 ;
        tmp_1(0,1) = i2 ;
        tmp_1(0,2) = i3 ;
        mat ghost_mat1 = tmp_1 ;
        std::sort( ghost_mat1.begin(), ghost_mat1.end() ) ;
        int ii1 = ghost_mat1(0,0) ;
        int ii2 = ghost_mat1(0,1) ;
        int ii3 = ghost_mat1(0,2) ;
        
        //  ONLY (eta,eta,eta), (eta, eta2, xi), (eta,xi,xi), and (xi,xi,xi) contain nonzero elements
        //    proceed123= 0: no need to proceed. 1: only check the measurement model. 2: need to check both measurement and structural parts.
        int proceed123 = 0 ;
        if( ii1<noK_y && ii2<noK_y && ii3<noK_y ){
          
          //  This is (eta,eta,eta). At least, the measurement model will be checked.
          proceed123 = 1 ;
          
        }
        if( proceed123 == 1 ){
          
          double prod_load = 0.0 ;
          for ( int j=0; j<(noJ_y+noJ_x); j++ ) {
            
            mat beta_j = trans( loadmat.row(j) ) ;
            prod_load = beta_j(ii1,0)*beta_j(ii2,0)*beta_j(ii3,0) ;
            
            if( prod_load != 0.0 ) {
              break ;
            }				
          }
          if( prod_load==0.0 ){
            proceed123 = 0 ;
          }
          
        }
        
        if( proceed123==0 ){
          continue ;
        }

        //  Find the position of the sorted (i1,i2,i3) in the index matrix uniq_comb_3
        int row_no_123 = 0 ;
        for( int r_i=0; r_i<=total_row_3; r_i++ ){
          mat target_mat = uniq_comb_3.submat(r_i,0,r_i,2) ;
          
          int same_1 = 1 ;
          for( int loop=0; loop<3; loop++ ){
            if( ghost_mat1(0,loop)!=target_mat(0,loop) ){
              same_1 = 0 ;
            }
          }
          //  If same is still 1, then this combination has been found. 
          if( same_1==1 ){
            row_no_123 = uniq_comb_3(r_i,3) ;
            break ;
          }
        }
        
        //}
        
        for( int i4=0; i4<noK_yx; i4++ ){
          
          for( int i5=0; i5<noK_yx; i5++ ){
            
            for( int i6=0; i6<noK_yx; i6++ ){
              
              //  Sort i4,i5,i6 from smallest to largest.
              mat tmp_2 = zeros<mat>(1,3) ;
              tmp_2(0,0) = i4 ;
              tmp_2(0,1) = i5 ;
              tmp_2(0,2) = i6 ;
              mat ghost_mat2 = tmp_2 ;
              std::sort( ghost_mat2.begin(), ghost_mat2.end() ) ;
              int ii4 = ghost_mat2(0,0) ;
              int ii5 = ghost_mat2(0,1) ;
              int ii6 = ghost_mat2(0,2) ;
              
              //  ONLY (eta,eta,eta), (eta,xi,xi), and (xi,xi,xi) contain nonzero elements
              int proceed456 = 0 ;
              if( ii4<noK_y && ii5<noK_y && ii6<noK_y ){
                
                proceed456 = 1 ;
                

              }

              if( proceed456 == 1 ){
                double prod_load = 0.0 ;
                for ( int j=0; j<(noJ_y+noJ_x); j++ ) {
                  
                  mat beta_j = trans( loadmat.row(j) ) ;
                  prod_load = beta_j(ii4,0)*beta_j(ii5,0)*beta_j(ii6,0) ;
                  
                  if( prod_load != 0.0 ) {
                    break ;
                  }				
                }
                if( prod_load==0.0 ){
                  proceed456 = 0 ;
                }
              }
              
              if( proceed456==0 ){
                continue ;
              }
              else {
                //  Find the position of the sorted (i4,i5,i6) in the index matrix uniq_comb_3
                int row_no_456 = 0 ;
                for( int r_i=0; r_i<=total_row_3; r_i++ ){
                  mat target_mat = uniq_comb_3.submat(r_i,0,r_i,2) ;
                  
                  int same_2 = 1 ;
                  for( int loop=0; loop<3; loop++ ){
                    if( ghost_mat2(0,loop)!=target_mat(0,loop) ){
                      same_2 = 0 ;
                    }
                  }
                  //  If same is still 1, then this combination has been found. 
                  if( same_2==1 ){
                    row_no_456 = uniq_comb_3(r_i,3) ;
                    break ;
                  }
                }		    
                //  Sort the position of (i1,i2,i3) and (i4,i5,i6)
                mat pos_mat = ones<mat>(1,2) ;
                if( row_no_123<=row_no_456 ){
                  pos_mat(0,0) = row_no_123 ;
                  pos_mat(0,1) = row_no_456 ;
                }
                else {
                  pos_mat(0,0) = row_no_456 ;
                  pos_mat(0,1) = row_no_123 ;
                }
                // (i1,i2) (i3,i4) (i5,i6)  can be mapped into the matrix uniq_comb_2, since uniq_comb_2 is a noK_yx*noK_yx matrix. 
                mat all_comb = zeros<mat>(1,6) ;
                all_comb(0,0) = i1 ;
                all_comb(0,1) = i2 ;
                all_comb(0,2) = i3 ;
                all_comb(0,3) = i4 ;
                all_comb(0,4) = i5 ;
                all_comb(0,5) = i6 ;
                //  Index of (i1,i2) (i3,i4) (i5,i6), sorted from smallest to largest.
                mat tmp_3 = zeros<mat>(1,3) ;
                tmp_3(0,0) = uniq_comb_2( all_comb(0,0),all_comb(0,1) ) ;
                tmp_3(0,1) = uniq_comb_2( all_comb(0,2),all_comb(0,3) ) ;
                tmp_3(0,2) = uniq_comb_2( all_comb(0,4),all_comb(0,5) ) ; 
                mat ghost_mat3 = tmp_3 ;
                std::sort( ghost_mat3.begin(), ghost_mat3.end() ) ;
                mat pos2_mat = ghost_mat3 ;  //  Positions of (i1,i2) (i3,i4) (i5,i6).
                //  Now we need to find the uniuqe combinations and their frequencies.
                mat ghost_mat4 = join_rows(pos_mat,pos2_mat) ;
                //    We search the combinations from uniq_index_4 to see whether the provided combination exists or not.
                int maxsearch = uniq_index_3_4.n_rows ;
                int same_3 = 1 ;
                for( int j=0; j<maxsearch; j++ ){
                  
                  //  Check whether we have computed this.
                  mat target_mat = uniq_index_3_4.row(j) ;
                  same_3 = 1 ;
                  for( int loop=0; loop<5; loop++ ){
                    
                    if( ghost_mat4(0,loop)!=target_mat(0,loop) ){
                      same_3 = 0 ;
                    }
                    
                  }
                  //  This combination already exists.
                  if( same_3==1 ){
                    freq_4(j,0) = freq_4(j,0) + 1 ;
                    break ;
                  }
                  
                }
                
                //  If same_2 is still 0, then we have a new combination.
                if( same_3==0 ){
                  uniq_index_3_4 = join_cols( uniq_index_3_4,ghost_mat4 ) ;
                  freq_4 = join_cols( freq_4,ones<mat>(1,1) ) ;
                }
                
                // (i1,i4) (i2,i5) (i3,i6)  can be mapped into the matrix uniq_comb_2, since uniq_comb_2 is a noK_yx*noK_yx matrix. 
                //  Index of (i1,i4) (i2,i5) (i3,i6), sorted from smallest to largest.
                mat tmp_4 = zeros<mat>(1,3) ;
                tmp_4(0,0) = uniq_comb_2( all_comb(0,0),all_comb(0,3) ) ;
                tmp_4(0,1) = uniq_comb_2( all_comb(0,1),all_comb(0,4) ) ;
                tmp_4(0,2) = uniq_comb_2( all_comb(0,2),all_comb(0,5) ) ; 
                mat ghost_mat5 = tmp_4 ;
                std::sort( ghost_mat5.begin(), ghost_mat5.end() ) ;
                mat pos3_mat = ghost_mat5 ;  //  Positions of (i1,i4) (i2,i5) (i3,i6). 
                //  Now we need to find the uniuqe combinations and their frequencies.
                mat ghost_mat6 = join_rows(pos_mat,pos3_mat) ;
                //    We search the combinations from uniq_index_4 to see whether the provided combination exists or not.
                maxsearch = uniq_index_3_6.n_rows ;
                int same_4 = 1 ;
                for( int j=0; j<maxsearch; j++ ){
                  
                  //  Check whether we have computed this.
                  mat target_mat = uniq_index_3_6.row(j) ;
                  same_4 = 1 ;
                  for( int loop=0; loop<5; loop++ ){
                    
                    if( ghost_mat6(0,loop)!=target_mat(0,loop) ){
                      same_4 = 0 ;
                    }
                    
                  }
                  //  This combination already exists.
                  if( same_4==1 ){
                    freq_6(j,0) = freq_6(j,0) + 1 ;
                    break ;
                  }
                  
                }
                
                //  If same_2 is still 0, then we have a new combination.
                if( same_4==0 ){
                  uniq_index_3_6 = join_cols( uniq_index_3_6,ghost_mat6 ) ;
                  freq_6 = join_cols( freq_6,ones<mat>(1,1) ) ;
                }
                
              }
            }
          }
        }
        
      }
    }
  }
  
  uniq_index_3_4 = uniq_index_3_4.submat( 1,0,uniq_index_3_4.n_rows-1,4 ) ;
  uniq_index_3_6 = uniq_index_3_6.submat( 1,0,uniq_index_3_6.n_rows-1,4 ) ;
  freq_4 = freq_4.submat( 1,0,freq_4.n_rows-1,0 ) ;
  freq_6 = freq_6.submat( 1,0,freq_6.n_rows-1,0 ) ;
  
  return Rcpp::List::create(
    //Rcpp::Named("UniqComb_3rd_4") = join_rows(uniq_index_3_4,freq_4) ,
    //Rcpp::Named("UniqComb_3rd_6") = join_rows(uniq_index_3_6,freq_6) ,
    Rcpp::Named("Uniq3") =uniq_comb_3
  ) ;
}

//[[Rcpp::export]]
double SPSEM_Probit_ML_Object(arma::cube mode_eta_in, arma::cube mode_xi_in, arma::mat y, arma::mat x, arma::vec noL_y, arma::vec noL_x, arma::mat alpha_y, arma::mat beta_y, arma::mat alpha_x, arma::mat beta_x, arma::mat psi, arma::mat tau, arma::mat gamma, arma::mat phi, arma::mat mu, vec prop_all,  arma::mat ghp, arma::mat ghw){
  int py = y.n_cols;
  int px = x.n_cols;
  int k_eta = mode_eta_in.n_cols;
  int k_xi = mode_xi_in.n_cols;
  int noJ_x = beta_x.n_rows ;
  int noJ_y = beta_y.n_rows ;
  int noK_x = beta_x.n_cols ;
  int noK_y = beta_y.n_cols ;
  int noK_yx = noK_y + noK_x ;
  double pival = datum::pi ;
  mat psi_inv = inv(psi);
  int noGH=ghp.n_cols;
  int n_prop_all = prop_all.size();
   
  //For testing
  double ell_im_out = 0;
   
  int ssn = x.n_rows ;
  
  double log_lik = 0;
  
  
  for(int i=0;i<ssn; i++){
  
  
    double L_i = 0;
    vec y_i = trans(y.submat(i,0,i,noJ_y-1));
    vec x_i = trans(x.submat(i,0,i,noJ_x-1));
    
    
    for(int m=0; m<n_prop_all; m++){
    //int m=0;
      vec tau_m = tau.submat(0,m,noK_y-1,m);
      mat gamma_m = gamma.submat(0,m*noK_x,noK_y-1,(m+1)*noK_x-1);
      mat phi_m = phi.submat(0,m*noK_x,noK_x-1,(m+1)*noK_x-1);
      mat phi_m_inv = inv(phi_m);
      vec mu_m = mu.submat(0,m,noK_x-1,m);
      double prop_all_m = prop_all(m);
      
      //double ell_im = 0.0 ;
    
      vec mode_xi_im = trans(mode_xi_in.slice(m).row(i));
      vec mode_eta_im = trans(mode_eta_in.slice(m).row(i));
      vec mode_lat_im = join_cols( mode_eta_im, mode_xi_im ) ;
      
      mat mode_Hess_etaxi_im = h_im_Hess_latent_probitLink_fun(m, mode_eta_im, mode_xi_im, y_i, x_i, noL_y, noL_x, alpha_y, beta_y, alpha_x, beta_x, psi, tau_m, gamma_m, phi_m, mu_m, prop_all_m);
      
      mat inv_mode_Hess_etaxi = inv(mode_Hess_etaxi_im);
      
      for(int i=0;i<noK_yx-1;i++){
        for(int j=i+1;j<noK_yx;j++){
          inv_mode_Hess_etaxi(i,j) = inv_mode_Hess_etaxi(j,i);
        }
      }
      
      for(int i=0;i<noK_yx;i++){
        for(int j=0;j<noK_yx;j++){
          inv_mode_Hess_etaxi(i,j) = my_round(inv_mode_Hess_etaxi(i,j),6);
        }
      }
      
      //mat mode_Hess_etaxi_im = hess_in.slice(m).submat(i*noK_yx,0,(i+1)*noK_yx-1,noK_yx-1);
      mat lmat_im = arma::chol( -1.0*inv_mode_Hess_etaxi , "lower") ;
    
      //  Start to compute the likelihood function in the adaptive quadrature.
      double exp_h_val_im = 0.0 ;
    
      for( int gh=0; gh<noGH; gh++ ){
    
        //  Translate and dilate the quadrature points
        mat ghp_gh = ghp.col(gh) ;
        mat lat_i = ghp_gh ;
    
        mat lat_im_gh = sqrt(2.0)*lmat_im*ghp_gh + mode_lat_im ;
    
        vec eta_i = lat_im_gh.submat( 0, 0, noK_y-1, 0 ) ;
        vec xi_i = lat_im_gh.submat( noK_y, 0, noK_x+noK_y-1, 0 ) ;
      
         //  Need to compute the function values.
        double h_val_im_gh = h_im_probitLink_fun(m,eta_i,xi_i,y_i,x_i,noL_y,noL_x,alpha_y,beta_y,alpha_x,beta_x,psi,tau_m,gamma_m,phi_m,mu_m,prop_all_m);
        
        double w_exp_h_gh = ghw(gh,0)*exp(h_val_im_gh) ;
        exp_h_val_im = exp_h_val_im + w_exp_h_gh ; 
    
      }
      double ell_im = log(exp_h_val_im) + 0.5*noK_yx*log(2) - 0.5*log(det(-mode_Hess_etaxi_im));
      ell_im_out = ell_im;
      L_i = L_i + exp(ell_im);
    }
    double ell_i = log(L_i);
    log_lik = log_lik + ell_i;
  }
  
  return(log_lik);
  
}

//[[Rcpp::export]]
arma::mat SPSEM_Probit_ML_Grad_alpha_beta_AGHQ(arma::cube mode_eta_in, arma::cube mode_xi_in, arma::cube hess_in, arma::mat y, arma::mat x, arma::vec noL_y, arma::vec noL_x, arma::mat alpha_y, arma::vec alpha_y_pos, arma::mat beta_y, arma::mat beta_y_pos, int nbeta_y, arma::mat alpha_x, arma::vec alpha_x_pos, arma::mat beta_x, arma::mat beta_x_pos, int nbeta_x, arma::mat psi, arma::mat tau, arma::mat gamma, arma::mat phi, arma::mat mu, vec prop_all,  arma::mat ghp, arma::mat ghw, arma::mat ghp_eta, arma::vec ghp_eta_pos, arma::mat uniqsym3, arma::mat vec2mat_3rd, int account){
  int py = y.n_cols;
  int px = x.n_cols;
  int k_eta = mode_eta_in.n_cols;
  int k_xi = mode_xi_in.n_cols;
  int noJ_x = beta_x.n_rows ;
  int noJ_y = beta_y.n_rows ;
  int noK_x = beta_x.n_cols ;
  int noK_y = beta_y.n_cols ;
  int noK_yx = noK_y + noK_x ;
  int max_cat_y = max( noL_y ) ;
  int max_cat_x = max( noL_x ) ;
  double pival = datum::pi ;
  mat psi_inv = inv(psi);
  int noGH=ghp.n_cols;
  int no_sym3 = uniqsym3.n_rows ;
  int n_ghp_eta = ghp_eta.n_cols ;
  int n_prop_all = prop_all.size();
  
  int ssn = x.n_rows ;
  
  //  Initiate the returned gradients
  int n_alpha_y = alpha_y_pos.size() ;
  mat grad_alpha_y_all = zeros<mat>(n_alpha_y,ssn) ;
  int n_alpha_x = alpha_x_pos.size() ;
  mat grad_alpha_x_all = zeros<mat>(n_alpha_x,ssn) ;
  mat grad_beta_y_all = zeros<mat>(nbeta_y,ssn) ;
  mat grad_beta_x_all = zeros<mat>(nbeta_x,ssn) ;
  
  //  Start to compute the gradient
  //for (int i=0; i<ssn; i++) {}
  
  //One component, one individual. This is just for testing!!!!
  for(int i=0;i<ssn;i++){

    mat grad_alpha_y = zeros<mat>(noJ_y,max_cat_y-1) ;
    mat grad_beta_y = zeros<mat>(noJ_y,noK_y) ;
    mat grad_alpha_x = zeros<mat>(noJ_x,max_cat_x-1) ;
    mat grad_beta_x = zeros<mat>(noJ_x,noK_x) ;
    
    double L_i = 0;
    
    for(int m=0; m<n_prop_all; m++){
    
      mat mode_d3h_d3_uniq = zeros<mat>( no_sym3,1 ) ;
        
      vec y_i = trans(y.submat(i,0,i,noJ_y-1));
      vec x_i = trans(x.submat(i,0,i,noJ_x-1));
      
      vec tau_m = tau.submat(0,m,noK_y-1,m);
      mat gamma_m = gamma.submat(0,m*noK_x,noK_y-1,(m+1)*noK_x-1);
      mat phi_m = phi.submat(0,m*noK_x,noK_x-1,(m+1)*noK_x-1);
      mat phi_m_inv = inv(phi_m);
      vec mu_m = mu.submat(0,m,noK_x-1,m);
      double prop_m = prop_all(m);
      double prop_all_m = prop_all(m);
      
      vec mode_eta_im = trans(mode_eta_in.slice(m).row(i));
      vec mode_xi_im = trans(mode_xi_in.slice(m).row(i));
      mat mode_Hess_etaxi_im = h_im_Hess_latent_probitLink_fun(m, mode_eta_im, mode_xi_im, y_i, x_i, noL_y, noL_x, alpha_y, beta_y, alpha_x, beta_x, psi, tau_m, gamma_m, phi_m, mu_m, prop_all_m);
      mat inv_mode_Hess_etaxi = inv(mode_Hess_etaxi_im);
      
      for(int i=0;i<noK_yx-1;i++){
        for(int j=i+1;j<noK_yx;j++){
          inv_mode_Hess_etaxi(i,j) = inv_mode_Hess_etaxi(j,i);
        }
      }
      
      for(int i=0;i<noK_yx;i++){
        for(int j=0;j<noK_yx;j++){
          inv_mode_Hess_etaxi(i,j) = my_round(inv_mode_Hess_etaxi(i,j),6);
        }
      }
      
      mat lmat = arma::chol( -1.0*inv_mode_Hess_etaxi, "lower") ;
    
      
      //  Start to compute the likelihood function in the adaptive quadrature.
      double exp_h_val_im = 0.0 ;
      
      
      // //  Fixed parameters are included in the log(det(Hessian)) part.
      // //    The matrix L contains fixed parameters. Actually t(dL)/dparameter
      mat chol_dLmat_dalphay = zeros<mat>( noJ_y*noK_yx,(max_cat_y-1)*noK_yx ) ;
      mat chol_dLmat_dbetay = zeros<mat>( noJ_y*noK_yx,noK_y*noK_yx ) ;
      mat chol_dLmat_dalphax = zeros<mat>(noJ_x*noK_yx,(max_cat_x-1)*noK_yx) ;
      mat chol_dLmat_dbetax = zeros<mat>(noJ_x*noK_yx,noK_x*noK_yx) ;
      // 
      // //  With respect to alpha_y and beta_y
      mat grad_alpha_y_im = zeros<mat>(noJ_y,max_cat_y-1) ;
      mat grad_beta_y_im = zeros<mat>(noJ_y,noK_y) ;
      mat dlatent_dalphay = zeros<mat>( noK_yx*noJ_y,max_cat_y-1 ) ;
      mat dlatent_dbetay = zeros<mat>( noK_yx*noJ_y,noK_y ) ;
      
      //  Measurement model: y part
      for (int j=0; j<noJ_y; j++) {
        
        int obsy_ij = y(i,j) ; //  xin starts from 1.
        
        double cond_mean = trace( beta_y.row(j)*mode_eta_im ) ;
        mat beta_y_j = trans(beta_y.row(j)) ;
        mat bbt = beta_y_j*trans(beta_y_j) ;
        double ratio_b = 0.0 ;
        double ratio_s = 0.0 ;
        double alp_cond_mean_b = 0.0 ;
        double alp_cond_mean_s = 0.0 ;
        double p_ij = 0.0 ;
        
        if( obsy_ij==1 ) {
          
          alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
          p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 ) /p_ij ;
          
        }
        else if ( obsy_ij==noL_y(j) ) {
          
          alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
          p_ij = 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
          
        }
        else {
          
          alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
          alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
          
          p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
          
        }
        
        //mode_hess_eta = mode_hess_eta + ( alp_cond_mean_s*ratio_s - alp_cond_mean_b*ratio_b  - pow( ratio_s - ratio_b,2 ) )*bbt ;
        
        if( account==1 ){
          
          //double ratio_b_s = ratio_s - ratio_b ;
          
          //  Compute all third order partial derivatives for further use.
          double d3h_const = ratio_b - pow(alp_cond_mean_b,2)*ratio_b - ratio_s + pow(alp_cond_mean_s,2)*ratio_s - 3.0*( ratio_s - ratio_b )*( alp_cond_mean_s*ratio_s - alp_cond_mean_b*ratio_b ) + 2.0*pow(ratio_s-ratio_b,3) ;
          for (int rno=0; rno<no_sym3; rno++){
            
            int i1 = uniqsym3(rno,0) ;
            int i2 = uniqsym3(rno,1) ;
            int i3 = uniqsym3(rno,2) ;
            //  Only for (eta,eta,eta)
            if( i1<noK_y && i2<noK_y && i3<noK_y ){
              
              mode_d3h_d3_uniq(rno,0) = mode_d3h_d3_uniq(rno,0) + beta_y_j(i1,0)*beta_y_j(i2,0)*beta_y_j(i3,0)*d3h_const ;
              
            }
            
          }
          
        }
        
      }
      
      //  Measurement model: x part
      for (int j=0; j<noJ_x; j++) {
        
        int obsx_ij = x(i,j) ; //  xin starts from 1.
        
        double cond_mean = trace( beta_x.row(j)*mode_xi_im ) ;
        mat beta_x_j = trans(beta_x.row(j)) ;
        mat bbt = beta_x_j*trans(beta_x_j) ;
        double ratio_b = 0.0 ;
        double ratio_s = 0.0 ;
        double alp_cond_mean_b = 0.0 ;
        double alp_cond_mean_s = 0.0 ;
        double p_ij = 0.0 ;
        
        if( obsx_ij==1 ) {
          
          alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
          p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 ) / p_ij ;
          
        }
        else if ( obsx_ij==noL_x(j) ) {
          
          alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
          p_ij = 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
          
        }
        else {
          
          alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
          alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
          
          p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
          
        }
        
        //mode_hess_xi = mode_hess_xi + ( alp_cond_mean_s*ratio_s - alp_cond_mean_b*ratio_b  - pow( ratio_s - ratio_b,2 ) )*bbt ;
        
        if( account==1 ){
          
          double ratio_b_s = ratio_s - ratio_b ;
          
          //  Compute all third order partial derivatives for further use.
          double d3h_d3_const = ratio_b - pow(alp_cond_mean_b,2)*ratio_b - ratio_s + pow(alp_cond_mean_s,2)*ratio_s - 3.0*ratio_b_s*( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s ) + 2.0*pow(ratio_b_s,3) ;
          for (int rno=0; rno<no_sym3; rno++){
            
            int i1 = uniqsym3(rno,0) - noK_y ;
            int i2 = uniqsym3(rno,1) - noK_y ;
            int i3 = uniqsym3(rno,2) - noK_y ;
            //  Only for (xi,xi,xi)
            if( i1>=0 && i2>=0 && i3>=0 ){
              
              mode_d3h_d3_uniq(rno,0) = mode_d3h_d3_uniq(rno,0) + beta_x_j(i1,0)*beta_x_j(i2,0)*beta_x_j(i3,0)*d3h_d3_const ;
              
            }
            
          }
          
        }
        
      }
      
      
      
      
      
      for (int j=0; j<noJ_y; j++) {
        
        int obsy_ij = y(i,j) ; //  xin starts from 1.
        
        double cond_mean = trace( beta_y.row(j)*mode_eta_im ) ;
        mat beta_y_j = trans(beta_y.row(j)) ;
        mat bbt = beta_y_j*trans(beta_y_j) ;
        double ratio_b = 0.0 ;
        double ratio_s = 0.0 ;
        double alp_cond_mean_b = 0.0 ;
        double alp_cond_mean_s = 0.0 ;
        
        if( obsy_ij==1 ) {
          
          alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
          
          double ratio_b_p2= pow(ratio_b,2) ;
          double ratio_b_p3 = pow(ratio_b,3) ;
          
          //  w.r.t. alpha
          mat d3h_deta2alpha_jl = ( (-1.0 + pow(alp_cond_mean_b,2))*ratio_b + 3.0*alp_cond_mean_b*ratio_b_p2+ 2.0*ratio_b_p3 )*bbt ;
          mat d3h_detaxi_idalpha = zeros<mat>(noK_y,noK_x) ;
          mat d3h_dxi2alpha_jl = zeros<mat>(noK_x,noK_x) ;
          mat dHess_etaxi_dalpha = join_cols( join_rows(d3h_deta2alpha_jl,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_y_im(j,obsy_ij-1) = grad_alpha_y_im(j,obsy_ij-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(0,0,noK_y-1,noK_y-1)*d3h_deta2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphay.submat( j*noK_yx,0,(j+1)*noK_yx-1,noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between xi and alpha
          mat d2h_dlatentalpha = zeros<mat>(noK_yx,1) ;
          d2h_dlatentalpha.submat(0,0,noK_y-1,0) = ( alp_cond_mean_b*ratio_b + ratio_b_p2 )*beta_y_j ;
          dlatent_dalphay.submat( j*noK_yx, obsy_ij-1, (j+1)*noK_yx-1, obsy_ij-1 ) = dlatent_dalphay.submat( j*noK_yx, obsy_ij-1, (j+1)*noK_yx-1, obsy_ij-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  w.r.t. beta
          for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
            
            mat dbeta_y_j = zeros<mat>( noK_y,1 ) ;
            int s = beta_y_pos( j,jp+1 )-1 ;
            dbeta_y_j( s,0 ) = 1.0 ;
            mat d_bbt = dbeta_y_j*trans(beta_y_j) + beta_y_j*trans(dbeta_y_j) ;
            
            mat d3h_deta2beta = mode_eta_im(s,0)*( ratio_b*( 1.0 - pow(alp_cond_mean_b,2) ) - 3.0*alp_cond_mean_b*ratio_b_p2 - 2.0*ratio_b_p3 )*bbt - ( alp_cond_mean_b*ratio_b + ratio_b_p2 )*d_bbt ;
            mat d3h_detaxi_idbeta = zeros<mat>(noK_y,noK_x) ;
            mat d3h_dxi2beta = zeros<mat>(noK_x,noK_x) ;
            mat dHess_etaxi_dbeta = join_cols( join_rows(d3h_deta2beta,d3h_detaxi_idbeta), join_rows(trans(d3h_detaxi_idbeta),d3h_dxi2beta) ) ;
            //    log_det(Hessian)
            grad_beta_y_im(j,s) = grad_beta_y_im(j,s) - 0.5*trace(inv_mode_Hess_etaxi.submat(0,0,noK_y-1,noK_y-1)*d3h_deta2beta) ;
            //    Dependence due to L.
            chol_dLmat_dbetay.submat( j*noK_yx,s*noK_yx,(j+1)*noK_yx-1,(s+1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dbeta*lmat ) ) ;
            //    Account for the dependence between eta and beta
            mat d2h_dlatentbeta = zeros<mat>(noK_yx,1) ;
            d2h_dlatentbeta.submat(0,0,noK_y-1,0) = -1.0*mode_eta_im(s,0)*( alp_cond_mean_b*ratio_b + ratio_b_p2 )*beta_y_j - ratio_b*dbeta_y_j ;
            dlatent_dbetay.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) = dlatent_dbetay.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) - inv_mode_Hess_etaxi*d2h_dlatentbeta ;
            
          }
          
        }
        else if ( obsy_ij==noL_y(j) ) {
          
          alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/( 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ) ;
          
          double ratio_s_p2= pow(ratio_s,2) ;
          double ratio_s_p3 = pow(ratio_s,3) ;
          
          //  w.r.t. alpha
          mat d3h_deta2alpha_jl = ( ( 1.0-pow(alp_cond_mean_s,2) )*ratio_s + 3.0*alp_cond_mean_s*ratio_s_p2 - 2.0*ratio_s_p3 )*bbt ;
          mat d3h_detaxi_idalpha = zeros<mat>(noK_y,noK_x) ;
          mat d3h_dxi2alpha_jl = zeros<mat>(noK_x,noK_x) ;
          mat dHess_etaxi_dalpha = join_cols( join_rows(d3h_deta2alpha_jl,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_y_im(j,obsy_ij-1-1) = grad_alpha_y_im(j,obsy_ij-1-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(0,0,noK_y-1,noK_y-1)*d3h_deta2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphay.submat( j*noK_yx,(obsy_ij-1-1)*noK_yx,(j+1)*noK_yx-1,(obsy_ij-1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between xi and alpha
          mat d2h_dlatentalpha = zeros<mat>(noK_yx,1) ;
          d2h_dlatentalpha.submat(0,0,noK_y-1,0) = ( -1.0*alp_cond_mean_s*ratio_s + ratio_s_p2 )*beta_y_j ;
          dlatent_dalphay.submat( j*noK_yx, obsy_ij-1-1, (j+1)*noK_yx-1, obsy_ij-1-1 ) = dlatent_dalphay.submat( j*noK_yx, obsy_ij-1-1, (j+1)*noK_yx-1, obsy_ij-1-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  w.r.t. beta
          for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
            
            mat dbeta_y_j = zeros<mat>( noK_y,1 ) ;
            int s = beta_y_pos( j,jp+1 )-1 ;
            dbeta_y_j( s,0 ) = 1.0 ;
            mat d_bbt = dbeta_y_j*trans(beta_y_j) + beta_y_j*trans(dbeta_y_j) ;
            
            mat d3h_deta2beta = mode_eta_im(s,0)*( ratio_s*( -1.0 + pow(alp_cond_mean_s,2) ) - 3.0*alp_cond_mean_s*ratio_s_p2 + 2.0*ratio_s_p3 )*bbt + ( alp_cond_mean_s*ratio_s - ratio_s_p2 )*d_bbt ;
            mat d3h_detaxi_idbeta = zeros<mat>(noK_y,noK_x) ;
            mat d3h_dxi2beta = zeros<mat>(noK_x,noK_x) ;
            mat dHess_etaxi_dbeta = join_cols( join_rows(d3h_deta2beta,d3h_detaxi_idbeta), join_rows(trans(d3h_detaxi_idbeta),d3h_dxi2beta) ) ;
            
            //    log_det(Hessian)
            grad_beta_y_im(j,s) = grad_beta_y_im(j,s) - 0.5*trace(inv_mode_Hess_etaxi.submat(0,0,noK_y-1,noK_y-1)*d3h_deta2beta) ;
            //    Dependence due to L.
            chol_dLmat_dbetay.submat( j*noK_yx,s*noK_yx,(j+1)*noK_yx-1,(s+1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dbeta*lmat ) ) ;
            //  Account for the dependence between eta and beta
            mat d2h_dlatentbeta = zeros<mat>(noK_yx,1) ;
            d2h_dlatentbeta.submat(0,0,noK_y-1,0) = mode_eta_im(s,0)*( alp_cond_mean_s*ratio_s - ratio_s_p2 )*beta_y_j + ratio_s*dbeta_y_j ;
            dlatent_dbetay.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) = dlatent_dbetay.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) - inv_mode_Hess_etaxi*d2h_dlatentbeta ;
            
          }
          
        }
        else {
          
          alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
          alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
          
          double p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
          
          //  w.r.t. alpha
          //    Regarding alpha_(obsx_ij)
          mat d3h_deta2alpha_jl = ( ( -1.0 + pow(alp_cond_mean_b,2) )*ratio_b + 3.0*alp_cond_mean_b*pow(ratio_b,2) - (alp_cond_mean_s+2.0*alp_cond_mean_b)*ratio_b*ratio_s + 2.0*ratio_b*pow(ratio_b-ratio_s,2) )*bbt ;
          mat d3h_detaxi_idalpha = zeros<mat>(noK_y,noK_x) ;
          mat d3h_dxi2alpha_jl = zeros<mat>(noK_x,noK_x) ;
          mat dHess_etaxi_dalpha = join_cols( join_rows(d3h_deta2alpha_jl,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_y_im(j,obsy_ij-1) = grad_alpha_y_im(j,obsy_ij-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(0,0,noK_y-1,noK_y-1)*d3h_deta2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphay.submat( j*noK_yx,(obsy_ij-1)*noK_yx,(j+1)*noK_yx-1,obsy_ij*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between eta and alpha
          mat d2h_dlatentalpha = zeros<mat>(noK_yx,1) ;
          d2h_dlatentalpha.submat(0,0,noK_y-1,0) = ( alp_cond_mean_b*ratio_b + pow(ratio_b,2) - ratio_b*ratio_s )*beta_y_j ;
          dlatent_dalphay.submat( j*noK_yx, obsy_ij-1, (j+1)*noK_yx-1, obsy_ij-1 ) = dlatent_dalphay.submat( j*noK_yx, obsy_ij-1, (j+1)*noK_yx-1, obsy_ij-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  Regarding alpha_(obsx_ij-1)
          d3h_deta2alpha_jl = ( ( 1.0 - pow(alp_cond_mean_s,2) )*ratio_s + 3.0*alp_cond_mean_s*pow(ratio_s,2) - (alp_cond_mean_b+2.0*alp_cond_mean_s)*ratio_b*ratio_s - 2.0*ratio_s*pow(ratio_b-ratio_s,2) )*bbt ;
          dHess_etaxi_dalpha = join_cols( join_rows(d3h_deta2alpha_jl,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_y_im(j,obsy_ij-1-1) = grad_alpha_y_im(j,obsy_ij-1-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(0,0,noK_y-1,noK_y-1)*d3h_deta2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphay.submat( j*noK_yx,(obsy_ij-1-1)*noK_yx,(j+1)*noK_yx-1,(obsy_ij-1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between eta and alpha
          d2h_dlatentalpha.submat(0,0,noK_y-1,0) = ( -1.0*(alp_cond_mean_s)*ratio_s - ratio_s*ratio_b + pow(ratio_s,2) )*beta_y_j ;
          dlatent_dalphay.submat( j*noK_yx, obsy_ij-1-1, (j+1)*noK_yx-1, obsy_ij-1-1 ) = dlatent_dalphay.submat( j*noK_yx, obsy_ij-1-1, (j+1)*noK_yx-1, obsy_ij-1-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  w.r.t. beta
          for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
            
            mat dbeta_y_j = zeros<mat>( noK_y,1 ) ;
            int s = beta_y_pos( j,jp+1 )-1 ;
            dbeta_y_j( s,0 ) = 1.0 ;
            mat d_bbt = dbeta_y_j*trans(beta_y_j) + beta_y_j*trans(dbeta_y_j) ;
            
            mat d3h_deta2beta = mode_eta_im(s,0)*( ratio_b - pow(alp_cond_mean_b,2)*ratio_b - ratio_s + pow(alp_cond_mean_s,2)*ratio_s - 3.0*( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s )*( -1.0*ratio_b+ratio_s ) + 2.0*pow( -1.0*ratio_b+ratio_s,3 ) )*bbt + ( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s - pow( -1.0*ratio_b+ratio_s,2 ) )*d_bbt ;
            mat d3h_detaxi_idbeta = zeros<mat>(noK_y,noK_x) ;
            mat d3h_dxi2beta = zeros<mat>(noK_x,noK_x) ;
            mat dHess_etaxi_dbeta = join_cols( join_rows(d3h_deta2beta,d3h_detaxi_idbeta), join_rows(trans(d3h_detaxi_idbeta),d3h_dxi2beta) ) ;
            //    log_det(Hessian)
            grad_beta_y_im(j,s) = grad_beta_y_im(j,s) - 0.5*trace(inv_mode_Hess_etaxi.submat(0,0,noK_y-1,noK_y-1)*d3h_deta2beta) ;
            //    Dependence due to L.
            chol_dLmat_dbetay.submat( j*noK_yx,s*noK_yx,(j+1)*noK_yx-1,(s+1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dbeta*lmat ) ) ;
            //  Account for the dependence between xi and beta
            mat d2h_dlatentbeta = zeros<mat>(noK_y+noK_x,1) ;
            d2h_dlatentbeta.submat(0,0,noK_y-1,0) = mode_eta_im(s,0)*( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s - pow( -1.0*ratio_b+ratio_s,2 ) )*beta_y_j + ( -1.0*ratio_b+ratio_s )*dbeta_y_j ;
            dlatent_dbetay.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) = dlatent_dbetay.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) - inv_mode_Hess_etaxi*d2h_dlatentbeta ;
            
          }
          
        }
        
      }
      
      //  With respect to alpha_x and beta_x
      mat grad_alpha_x_im = zeros<mat>(noJ_x,max_cat_x-1) ;
      mat grad_beta_x_im = zeros<mat>(noJ_x,noK_x) ;
      mat dlatent_dalphax = zeros<mat>( noK_yx*noJ_x,max_cat_x-1 ) ;
      mat dlatent_dbetax = zeros<mat>( noK_yx*noJ_x,noK_x ) ;
      
      //  x part second
      for (int j=0; j<noJ_x; j++) {
        
        int obsx_ij = x(i,j) ; //  xin starts from 1.
        
        double cond_mean = trace( beta_x.row(j)*mode_xi_im ) ;
        mat beta_x_j = trans(beta_x.row(j)) ;
        mat bbt = beta_x_j*trans(beta_x_j) ;
        double ratio_b = 0.0 ;
        double ratio_s = 0.0 ;
        double alp_cond_mean_b = 0.0 ;
        double alp_cond_mean_s = 0.0 ;
        
        if( obsx_ij==1 ) {
          
          alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 ) /R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
          double ratio_b_p2= pow(ratio_b,2) ;
          double ratio_b_p3 = pow(ratio_b,3) ;
          
          //  w.r.t. alpha
          mat d3h_dxi2alpha_jl = ( (-1.0 + pow(alp_cond_mean_b,2))*ratio_b + 3.0*alp_cond_mean_b*ratio_b_p2 + 2.0*ratio_b_p3 )*bbt ;
          mat d3h_d2eta_idalpha = zeros<mat>(noK_y,noK_y) ;
          mat d3h_detaxi_idalpha = zeros<mat>(noK_y,noK_x) ;
          mat dHess_etaxi_dalpha = join_cols( join_rows(d3h_d2eta_idalpha,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_x_im(j,obsx_ij-1) = grad_alpha_x_im(j,obsx_ij-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*d3h_dxi2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphax.submat( j*noK_yx,0,(j+1)*noK_yx-1,noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between xi and alpha
          mat d2h_dlatentalpha = zeros<mat>(noK_yx,1) ;
          d2h_dlatentalpha.submat(noK_y,0,noK_yx-1,0) = ( alp_cond_mean_b*ratio_b + ratio_b_p2 )*beta_x_j ;
          dlatent_dalphax.submat( j*noK_yx, obsx_ij-1, (j+1)*noK_yx-1, obsx_ij-1 ) = dlatent_dalphax.submat( j*noK_yx, obsx_ij-1, (j+1)*noK_yx-1, obsx_ij-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  w.r.t. beta
          for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
            
            mat dbeta_x_j = zeros<mat>( noK_x,1 ) ;
            int s = beta_x_pos( j,jp+1 )-1 ;
            dbeta_x_j( s,0 ) = 1.0 ;
            mat d_bbt = dbeta_x_j*trans(beta_x_j) + beta_x_j*trans(dbeta_x_j) ;
            
            mat d3h_dxi2beta = mode_xi_im(s,0)*( ratio_b*( 1.0 - pow(alp_cond_mean_b,2) ) - 3.0*alp_cond_mean_b*ratio_b_p2 - 2.0*ratio_b_p3 )*bbt - ( alp_cond_mean_b*ratio_b + ratio_b_p2 )*d_bbt ;
            mat d3h_d2eta_idbeta = zeros<mat>(noK_y,noK_y) ;
            mat d3h_detaxi_idbeta = zeros<mat>(noK_y,noK_x) ;
            mat dHess_etaxi_dbeta = join_cols( join_rows(d3h_d2eta_idbeta,d3h_detaxi_idbeta), join_rows(trans(d3h_detaxi_idbeta),d3h_dxi2beta) ) ;
            //    log_det(Hessian)
            grad_beta_x_im(j,s) = grad_beta_x_im(j,s) - 0.5*trace(inv_mode_Hess_etaxi.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*d3h_dxi2beta) ;
            //    Dependence due to L.
            chol_dLmat_dbetax.submat( j*noK_yx,s*noK_yx,(j+1)*noK_yx-1,(s+1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dbeta*lmat ) ) ;
            //  Account for the dependence between xi and beta
            mat d2h_dlatentbeta = zeros<mat>(noK_yx,1) ;
            d2h_dlatentbeta.submat(noK_y,0,noK_yx-1,0) = -1.0*mode_xi_im(s,0)*( alp_cond_mean_b*ratio_b + ratio_b_p2 )*beta_x_j - ratio_b*dbeta_x_j ;
            dlatent_dbetax.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) = dlatent_dbetax.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) - inv_mode_Hess_etaxi*d2h_dlatentbeta ;
            
          }
          
        }
        else if ( obsx_ij==noL_x(j) ) {
          
          alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/( 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ) ;
          double ratio_s_p2= pow(ratio_s,2) ;
          double ratio_s_p3 = pow(ratio_s,3) ;
          //double ratio_s_p4 = pow(ratio_s,4) ;
          
          //  w.r.t. alpha
          mat d3h_dxi2alpha_jl = ( ( 1.0-pow(alp_cond_mean_s,2) )*ratio_s + 3.0*alp_cond_mean_s*ratio_s_p2 - 2.0*ratio_s_p3 )*bbt ;
          mat d3h_d2eta_idalpha = zeros<mat>(noK_y,noK_y) ;
          mat d3h_detaxi_idalpha = zeros<mat>(noK_y,noK_x) ;
          mat dHess_etaxi_dalpha = join_cols( join_rows(d3h_d2eta_idalpha,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_x_im(j,obsx_ij-1-1) = grad_alpha_x_im(j,obsx_ij-1-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*d3h_dxi2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphax.submat( j*noK_yx,(obsx_ij-1-1)*noK_yx,(j+1)*noK_yx-1,(obsx_ij-1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between xi and alpha
          mat d2h_dlatentalpha = zeros<mat>(noK_yx,1) ;
          d2h_dlatentalpha.submat(noK_y,0,noK_yx-1,0) = ( -1.0*alp_cond_mean_s*ratio_s + ratio_s_p2 )*beta_x_j ;
          dlatent_dalphax.submat( j*noK_yx, obsx_ij-1-1, (j+1)*noK_yx-1, obsx_ij-1-1 ) = dlatent_dalphax.submat( j*noK_yx, obsx_ij-1-1, (j+1)*noK_yx-1, obsx_ij-1-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  w.r.t. beta
          for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
            
            mat dbeta_x_j = zeros<mat>( noK_x,1 ) ;
            int s = beta_x_pos( j,jp+1 )-1 ;
            dbeta_x_j( s,0 ) = 1.0 ;
            mat d_bbt = dbeta_x_j*trans(beta_x_j) + beta_x_j*trans(dbeta_x_j) ;
            
            mat d3h_dxi2beta = mode_xi_im(s,0)*( ratio_s*( -1.0 + pow(alp_cond_mean_s,2) ) - 3.0*alp_cond_mean_s*ratio_s_p2 + 2.0*ratio_s_p3 )*bbt + ( alp_cond_mean_s*ratio_s - ratio_s_p2 )*d_bbt ;
            mat d3h_d2eta_idbeta = zeros<mat>(noK_y,noK_y) ;
            mat d3h_detaxi_idbeta = zeros<mat>(noK_y,noK_x) ;
            mat dHess_etaxi_dbeta = join_cols( join_rows(d3h_d2eta_idbeta,d3h_detaxi_idbeta), join_rows(trans(d3h_detaxi_idbeta),d3h_dxi2beta) ) ;
            //    log_det(Hessian)
            grad_beta_x_im(j,s) = grad_beta_x_im(j,s) - 0.5*trace(inv_mode_Hess_etaxi.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*d3h_dxi2beta) ;
            //    Dependence due to L.
            chol_dLmat_dbetax.submat( j*noK_yx,s*noK_yx,(j+1)*noK_yx-1,(s+1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dbeta*lmat ) ) ;
            //  Account for the dependence between xi and beta
            mat d2h_dlatentbeta = zeros<mat>(noK_yx,1) ;
            d2h_dlatentbeta.submat(noK_y,0,noK_yx-1,0) = mode_xi_im(s,0)*( alp_cond_mean_s*ratio_s - ratio_s_p2 )*beta_x_j + ratio_s*dbeta_x_j ;
            dlatent_dbetax.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) = dlatent_dbetax.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) - inv_mode_Hess_etaxi*d2h_dlatentbeta ;
            
          }
          
        }
        else {
          
          alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
          alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
          double p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
          ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
          ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
          
          //  w.r.t. alpha
          //    Regarding alpha_(obsx_ij)
          mat d3h_dxi2alpha_jl = ( ( -1.0 + pow(alp_cond_mean_b,2) )*ratio_b - ( -3.0*alp_cond_mean_b*pow(ratio_b,2) + (alp_cond_mean_s+2.0*alp_cond_mean_b)*ratio_b*ratio_s ) + 2.0*ratio_b*pow(ratio_b-ratio_s,2) )*bbt ;
          mat d3h_d2eta_idalpha = zeros<mat>(noK_y,noK_y) ;
          mat d3h_detaxi_idalpha = zeros<mat>(noK_y,noK_x) ;
          mat dHess_etaxi_dalpha = join_cols( join_rows(d3h_d2eta_idalpha,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_x_im(j,obsx_ij-1) = grad_alpha_x_im(j,obsx_ij-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*d3h_dxi2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphax.submat( j*noK_yx,(obsx_ij-1)*noK_yx,(j+1)*noK_yx-1,obsx_ij*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between xi and alpha
          mat d2h_dlatentalpha = zeros<mat>(noK_yx,1) ;
          d2h_dlatentalpha.submat(noK_y,0,noK_yx-1,0) = ( alp_cond_mean_b*ratio_b + pow(ratio_b,2) - ratio_b*ratio_s )*beta_x_j ;
          dlatent_dalphax.submat( j*noK_yx, obsx_ij-1, (j+1)*noK_yx-1, obsx_ij-1 ) = dlatent_dalphax.submat( j*noK_yx, obsx_ij-1, (j+1)*noK_yx-1, obsx_ij-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  Regarding alpha_(obsx_ij-1)
          d3h_dxi2alpha_jl = ( ( 1.0 - pow(alp_cond_mean_s,2) )*ratio_s + 3.0*alp_cond_mean_s*pow(ratio_s,2) - (alp_cond_mean_b+2.0*alp_cond_mean_s)*ratio_b*ratio_s - 2.0*ratio_s*pow(ratio_b-ratio_s,2) )*bbt ;
          //d3h_dxi2alpha_jl = ( 1.0-pow(alp_cond_mean_s,2) )*ratio_s*bbt - ( alp_cond_mean_b*ratio_b*ratio_s + 2.0*alp_cond_mean_s*ratio_b*ratio_s - 3.0*alp_cond_mean_s*pow(ratio_s,2) )*bbt - 2.0*ratio_s*pow( ratio_b-ratio_s,2)*bbt ;
          dHess_etaxi_dalpha = join_cols( join_rows(d3h_d2eta_idalpha,d3h_detaxi_idalpha), join_rows(trans(d3h_detaxi_idalpha),d3h_dxi2alpha_jl) ) ;
          //    log_det(Hessian)
          grad_alpha_x_im(j,obsx_ij-1-1) = grad_alpha_x_im(j,obsx_ij-1-1) - 0.5*trace( inv_mode_Hess_etaxi.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*d3h_dxi2alpha_jl ) ;
          //    Dependence due to L.
          chol_dLmat_dalphax.submat( j*noK_yx,(obsx_ij-1-1)*noK_yx,(j+1)*noK_yx-1,(obsx_ij-1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dalpha*lmat ) ) ;
          //  Account for the dependence between xi and alpha
          d2h_dlatentalpha.submat(noK_y,0,noK_yx-1,0) = ( -1.0*alp_cond_mean_s*ratio_s - ratio_s*ratio_b + pow(ratio_s,2) )*beta_x_j ;
          dlatent_dalphax.submat( j*noK_yx, obsx_ij-1-1, (j+1)*noK_yx-1, obsx_ij-1-1 ) = dlatent_dalphax.submat( j*noK_yx, obsx_ij-1-1, (j+1)*noK_yx-1, obsx_ij-1-1 ) - inv_mode_Hess_etaxi*d2h_dlatentalpha ;
          
          //  w.r.t. beta
          for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
            
            mat dbeta_x_j = zeros<mat>( noK_x,1 ) ;
            int s = beta_x_pos( j,jp+1 )-1 ;
            dbeta_x_j( s,0 ) = 1.0 ;
            mat d_bbt = dbeta_x_j*trans(beta_x_j) + beta_x_j*trans(dbeta_x_j) ;
            
            mat d3h_dxi2beta = mode_xi_im(s,0)*( ratio_b - pow(alp_cond_mean_b,2)*ratio_b - ratio_s + pow(alp_cond_mean_s,2)*ratio_s - 3.0*( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s )*( -1.0*ratio_b+ratio_s ) + 2.0*pow( -1.0*ratio_b+ratio_s,3 ) )*bbt + ( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s - pow( -1.0*ratio_b+ratio_s,2 ) )*d_bbt ;
            //mat d3h_dxi2beta = mode_xi_im(s,0)*( ratio_b - pow(alp_cond_mean_b,2)*ratio_b - ratio_s + pow(alp_cond_mean_s,2)*ratio_s )*bbt + ( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s )*d_bbt - ( mode_xi_im(s,0)*( -1.0*ratio_b+ratio_s )*( -1.0*alp_cond_mean_b*ratio_b +alp_cond_mean_s*ratio_s )*bbt + 2.0*mode_xi_im(s,0)*( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s )*( -1.0*ratio_b+ratio_s )*bbt + pow( -1.0*ratio_b+ratio_s,2 )*d_bbt ) + 2.0*mode_xi_im(s,0)*pow( -1.0*ratio_b+ratio_s,3 )*bbt ;
            mat d3h_d2eta_idbeta = zeros<mat>(noK_y,noK_y) ;
            mat d3h_detaxi_idbeta = zeros<mat>(noK_y,noK_x) ;
            mat dHess_etaxi_dbeta = join_cols( join_rows(d3h_d2eta_idbeta,d3h_detaxi_idbeta), join_rows(trans(d3h_detaxi_idbeta),d3h_dxi2beta) ) ;
            //    log_det(Hessian)
            grad_beta_x_im(j,s) = grad_beta_x_im(j,s) - 0.5*trace(inv_mode_Hess_etaxi.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*d3h_dxi2beta) ;
            //    Dependence due to L.
            chol_dLmat_dbetax.submat( j*noK_yx,s*noK_yx,(j+1)*noK_yx-1,(s+1)*noK_yx-1 ) = sqrt(2.0)*trans( lmat*chol_deri( trans(lmat)*dHess_etaxi_dbeta*lmat ) ) ;
            //  Account for the dependence between xi and beta
            mat d2h_dlatentbeta = zeros<mat>(noK_yx,1) ;
            d2h_dlatentbeta.submat(noK_y,0,noK_yx-1,0) = mode_xi_im(s,0)*( -1.0*alp_cond_mean_b*ratio_b + alp_cond_mean_s*ratio_s - pow( -1.0*ratio_b+ratio_s,2 ) )*beta_x_j + ( -1.0*ratio_b+ratio_s )*dbeta_x_j ;
            dlatent_dbetax.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) = dlatent_dbetax.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ) - inv_mode_Hess_etaxi*d2h_dlatentbeta ;
            
          }
          
        }
        
      }
      
      mat d3Hess_deta = zeros<mat>( noK_yx, noK_yx*noK_y ) ;
      mat d3Hess_dxi = zeros<mat>( noK_yx, noK_yx*noK_x ) ;
      if( account==1 ){
        
        mat d3h_dlat3all = vec2mat_3rd*mode_d3h_d3_uniq ;
        d3h_dlat3all.reshape( noK_yx, noK_yx*noK_yx ) ;
        d3Hess_deta = d3h_dlat3all.submat( 0, 0, noK_yx-1, noK_y*noK_yx-1 ) ;
        d3Hess_dxi = d3h_dlat3all.submat( 0, noK_y*noK_yx, noK_yx-1, noK_yx*noK_yx-1 ) ;
        
      }
      
      //  Here, compute dsqrt(2)*L/dlatent. This is needed to account for the dependence between the AGHQ points and the mode, in turn the parameters.
      mat dHess_etaxi_dlatent = join_rows(d3Hess_deta,d3Hess_dxi) ; // such as (eta,eta,xi,xi,xi)
      mat dLmat_dlatent = zeros<mat>( noK_yx,noK_yx*noK_yx ) ; 
      for (int j=0; j<noK_yx; j++){
        
        dLmat_dlatent.submat( 0, j*noK_yx, noK_yx-1, (j+1)*noK_yx-1 ) = sqrt(2.0)*lmat*chol_deri( trans(lmat)*dHess_etaxi_dlatent.submat( 0, j*noK_yx, noK_yx-1, (j+1)*noK_yx-1 )*lmat ) ;
        
      }  
      
      mat dh_dalphay_mat = zeros<mat>( noJ_y, (max_cat_y-1)*n_ghp_eta ) ;
      mat dh_dbetay_mat = zeros<mat>( noJ_y, noK_y*n_ghp_eta ) ;
      
      
      mat dh_deta_mat = zeros<mat>( noK_y, n_ghp_eta ) ;
      
      for( int gh=0; gh<n_ghp_eta; gh++ ){
        
        //h_val_eta(gh) = h_val_gh_common ;
        //  The current eta value
        mat eta_i = ghp_eta.col(gh) ;
        
        
        eta_i = sqrt(2.0)*lmat.submat(0,0,noK_y-1,noK_y-1)*ghp_eta.col(gh) + mode_eta_im ;
        
        //  y part first.
        mat dh_dalphay_mat_uniqEta = zeros<mat>(noJ_y,max_cat_y-1) ;
        mat dh_dbetay_mat_uniqEta = zeros<mat>(noJ_y,noK_y) ;
        for (int j=0; j<noJ_y; j++) {
          
          int obsy_ij = y(i,j) ; //  xin starts from 1.
          
          double cond_mean = trace( beta_y.row(j)*eta_i ) ;
          mat beta_y_j = trans(beta_y.row(j)) ;
          double ratio_b = 0.0 ;
          double ratio_s = 0.0 ;
          double alp_cond_mean_b = 0.0 ;
          double alp_cond_mean_s = 0.0 ;
          double p_ij = 0.0 ;
          
          if( obsy_ij==1 ) {
            
            alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
            p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
            ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
            
            //  w.r.t. alpha
            //    h part
            dh_dalphay_mat_uniqEta(j,obsy_ij-1) = dh_dalphay_mat_uniqEta(j,obsy_ij-1) + ratio_b ;
            
            //  w.r.t. beta
            for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
              
              int s = beta_y_pos( j,jp+1 )-1 ;
              //  The h part 
              dh_dbetay_mat_uniqEta(j,s) = dh_dbetay_mat_uniqEta(j,s) - ratio_b*eta_i(s,0) ;
              
            }
            
          }
          else if ( obsy_ij==noL_y(j) ) {
            
            alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
            p_ij = 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
            ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
            
            //  w.r.t. alpha
            //    h part
            dh_dalphay_mat_uniqEta(j,obsy_ij-1-1) = dh_dalphay_mat_uniqEta(j,obsy_ij-1-1) - ratio_s ; //  The extra -1 represents the category mj-1
            
            //  w.r.t. beta
            for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
              
              int s = beta_y_pos( j,jp+1 )-1 ;
              //  The h part 
              dh_dbetay_mat_uniqEta(j,s) = dh_dbetay_mat_uniqEta(j,s) + ratio_s*eta_i(s,0) ;
              
            }
            
          }
          else {
            
            alp_cond_mean_b = alpha_y(j,obsy_ij-1)-cond_mean ;
            alp_cond_mean_s = alpha_y(j,obsy_ij-1-1)-cond_mean ;
            
            p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
            ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
            ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
            
            //  w.r.t. alpha
            //    Regarding alpha_(obsx_ij)
            //    h part
            dh_dalphay_mat_uniqEta(j,obsy_ij-1) = dh_dalphay_mat_uniqEta(j,obsy_ij-1) + ratio_b ;
            
            //  Regarding alpha_(obsx_ij-1)
            //    h part
            dh_dalphay_mat_uniqEta(j,obsy_ij-1-1) = dh_dalphay_mat_uniqEta(j,obsy_ij-1-1) - ratio_s ;
            
            //  w.r.t. beta
            for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
              
              int s = beta_y_pos( j,jp+1 )-1 ;
              //  The h part  
              dh_dbetay_mat_uniqEta(j,s) = dh_dbetay_mat_uniqEta(j,s) + ( ratio_s - ratio_b )*eta_i(s,0) ;
              
            }
            
          }
          
          //h_val_eta(gh) = h_val_eta(gh) + log(p_ij) ;
          dh_deta_mat.col(gh) = dh_deta_mat.col(gh) + ( ratio_s - ratio_b )*beta_y_j ;
          
        }
        
        dh_dalphay_mat.submat( 0, gh*(max_cat_y-1), noJ_y-1, (gh+1)*(max_cat_y-1)-1 ) = dh_dalphay_mat_uniqEta ;
        dh_dbetay_mat.submat( 0, gh*noK_y, noJ_y-1, (gh+1)*noK_y-1 ) = dh_dbetay_mat_uniqEta ;
        
      }
      
      //  Start to compute the likelihood function in the adaptive quadrature.
      double exp_h_val = 0.0 ;
      mat dexp_h_val_detaxi = zeros<mat>(noK_yx,1) ;
      mat aghq_grad_alpha_y = zeros<mat>(noJ_y,max_cat_y-1) ;
      mat aghq_grad_beta_y = zeros<mat>(noJ_y,noK_y) ;
      mat aghq_grad_alpha_x = zeros<mat>(noJ_x,max_cat_x-1) ;
      mat aghq_grad_beta_x = zeros<mat>(noJ_x,noK_x) ;
      
      //    Sometimes, even the adaptive quadrature points (xi) will not change, so they can be computed once and repeated used. If they do change, we can just recompute it.
      vec cond_mean_x_old = zeros<vec>(noJ_x) ;
      vec p_ij_x_old = zeros<vec>(noJ_x) ;
      mat dh_dxi_old = zeros<mat>(noK_x,noJ_x) ;
      mat dh_dalphax_old = zeros<mat>(noJ_x,max_cat_x-1) ;
      mat dh_dbetax_old = zeros<mat>(noJ_x,noK_x) ;
      
      for( int gh=0; gh<noGH; gh++ ){
        
        //  Translate and dilate the quadrature points
        mat ghp_gh = ghp.col(gh) ;
        mat eta_i = ghp_gh.submat(0,0,noK_y-1,0) ;
        mat xi_i = ghp_gh.submat(noK_y,0,noK_yx-1,0) ;
        
          
        eta_i = sqrt(2.0)*lmat.submat(0,0,noK_y-1,noK_y-1)*ghp_gh.submat(0,0,noK_y-1,0) + mode_eta_im ;
        xi_i = sqrt(2.0)*( lmat.submat(noK_y,0,noK_yx-1,noK_y-1)*ghp_gh.submat(0,0,noK_y-1,0) + lmat.submat(noK_y,noK_y,noK_yx-1,noK_yx-1)*ghp_gh.submat(noK_y,0,noK_yx-1,0) ) + mode_xi_im ;
          
        
        double h_val_gh = h_im_probitLink_fun(m, eta_i, xi_i, y_i, x_i, noL_y, noL_x, alpha_y, beta_y, alpha_x, beta_x, psi, tau_m, gamma_m, phi_m, mu_m, prop_m);
        mat dh_detaxi = h_im_grad_latent_probitLink_fun(m, eta_i, xi_i, y_i, x_i, noL_y, noL_x, alpha_y, beta_y, alpha_x, beta_x, psi, tau_m, gamma_m, phi_m, mu_m, prop_m);
        mat dh_deta_i = dh_detaxi.submat(0,0,noK_y-1,0);
        mat dh_dxi_i = dh_detaxi.submat(noK_y,0,noK_yx-1,0);
      
      
        //  Start to compute the gradient
        //    With respect to alpha_x and beta_x
        mat dh_dalphax = zeros<mat>(noJ_x,max_cat_x-1) ;
        mat dh_dbetax = zeros<mat>(noJ_x,noK_x) ;
      
        
        for (int j=0; j<noJ_x; j++) {
          
          int obsx_ij = x(i,j) ; //  xin starts from 1.
          mat beta_x_j = trans(beta_x.row(j)) ;
          double cond_mean = trace( beta_x.row(j)*xi_i ) ;
          double p_ij = 0.0 ;
          //  If it is not the first quadrature point, we check whether we can use previous values. We often can use previous values if we have a simple structure.
          if( gh!=0 && cond_mean==cond_mean_x_old(j) ){
            
            //  Then, we can simply use the values from previous loop.
            p_ij = p_ij_x_old(j) ;
            dh_dalphax.row(j) = dh_dalphax_old.row(j) ;
            dh_dbetax.row(j) = dh_dbetax_old.row(j) ;
            
          }
          else {
            
            //  Now, we have to recompute things.
            double ratio_b = 0.0 ;
            double ratio_s = 0.0 ;
            double alp_cond_mean_b = 0.0 ;
            double alp_cond_mean_s = 0.0 ;
            
            if( obsx_ij==1 ) {
              alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
              p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) ;
              ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
              
              //  w.r.t. alpha
              //    h part
              dh_dalphax(j,obsx_ij-1) = dh_dalphax(j,obsx_ij-1) + ratio_b ;
              
              //  w.r.t. beta
              for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
                
                int s = beta_x_pos( j,jp+1 )-1 ;
                
                //  The h part 
                dh_dbetax(j,s) = dh_dbetax(j,s) - ratio_b*xi_i(s,0) ;
                
              }
              
            }
            else if ( obsx_ij==noL_x(j) ) {
              
              alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
              p_ij = 1.0 - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
              ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
              
              //  w.r.t. alpha
              //    h part
              dh_dalphax(j,obsx_ij-1-1) = dh_dalphax(j,obsx_ij-1-1) - ratio_s ; //  The extra -1 represents the category mj-1
              
              //  w.r.t. beta
              for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
                
                int s = beta_x_pos( j,jp+1 )-1 ;
                //  The h part 
                dh_dbetax(j,s) = dh_dbetax(j,s) + ratio_s*xi_i(s,0) ;
                
              }
              
            }
            else {
              
              alp_cond_mean_b = alpha_x(j,obsx_ij-1)-cond_mean ;
              alp_cond_mean_s = alpha_x(j,obsx_ij-1-1)-cond_mean ;
              p_ij = R::pnorm( alp_cond_mean_b, 0.0, 1.0, 1, 0 ) - R::pnorm( alp_cond_mean_s, 0.0, 1.0, 1, 0 ) ;
              ratio_b = R::dnorm( alp_cond_mean_b, 0.0, 1.0, 0 )/p_ij ;
              ratio_s = R::dnorm( alp_cond_mean_s, 0.0, 1.0, 0 )/p_ij ;
              
              //  w.r.t. alpha
              //    Regarding alpha_(obsx_ij)
              //    h part
              dh_dalphax(j,obsx_ij-1) = dh_dalphax(j,obsx_ij-1) + ratio_b ;
              
              //  Regarding alpha_(obsx_ij-1)
              //    h part
              dh_dalphax(j,obsx_ij-1-1) = dh_dalphax(j,obsx_ij-1-1) - ratio_s ;
              
              //  w.r.t. beta
              for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
                
                int s = beta_x_pos( j,jp+1 )-1 ;
                //  The h part  
                dh_dbetax(j,s) = dh_dbetax(j,s) + ( ratio_s - ratio_b )*xi_i(s,0) ;
                
              }
              
            }
            
            cond_mean_x_old(j) = cond_mean ;
            p_ij_x_old(j) = p_ij ;
            dh_dxi_old.col(j) = ( ratio_s - ratio_b )*beta_x_j ;
            dh_dalphax_old.row(j) = dh_dalphax.row(j) ;
            dh_dbetax_old.row(j) = dh_dbetax.row(j) ;
            
          }
          
    
          
        }
        double w_exp_h = ghw(gh,0)*exp(h_val_gh) ;
        exp_h_val = exp_h_val + w_exp_h ; 
        
        //    Account for the dependence between the estimated mode and the parameters.
        mat dagh_dlatent = eye<mat>(noK_yx,noK_yx) ;
        if( account==1 ){
          for (int j=0; j<noK_yx; j++) {
            
            //  We consider the derivative of the cholesky decomposition outside of the loop, including the coefficient sqrt(2).
            dagh_dlatent.col(j) = dagh_dlatent.col(j) + dLmat_dlatent.submat( 0, j*noK_yx, noK_yx-1, (j+1)*noK_yx-1 )*ghp_gh ;
            
          }
          dexp_h_val_detaxi = dexp_h_val_detaxi + w_exp_h*( trans(dagh_dlatent)*dh_detaxi ) ;
          
        }
        
        //    With respect to alpha_y and beta_y. Part of it has been computed previously.
        mat dh_dalphay = dh_dalphay_mat.submat( 0, ghp_eta_pos(gh)*(max_cat_y-1), noJ_y-1, (ghp_eta_pos(gh)+1)*(max_cat_y-1)-1 ) ;  
        mat dh_dbetay = dh_dbetay_mat.submat( 0, ghp_eta_pos(gh)*noK_y, noJ_y-1, (ghp_eta_pos(gh)+1)*noK_y-1 ) ;
        //      Dependence due to L.
        //dh_dalphay = dh_dalphay + kron( eye<mat>(noJ_y,noJ_y), trans(ghp_gh) )*chol_dLmat_dalphay*kron( eye<mat>(max_cat_y-1,max_cat_y-1), dh_detaxi ) ;
        //dh_dbetay = dh_dbetay + kron( eye<mat>(noJ_y,noJ_y), trans(ghp_gh) )*chol_dLmat_dbetay*kron( eye<mat>(noK_y,noK_y), dh_detaxi ) ;
        for (int j=0; j<noJ_y; j++){
          
          for (int k=0; k<(max_cat_y-1); k++){
            
            dh_dalphay(j,k) = dh_dalphay(j,k) + trace( trans(ghp_gh)*chol_dLmat_dalphay.submat( j*noK_yx, k*noK_yx, (j+1)*noK_yx-1, (k+1)*noK_yx-1 )*dh_detaxi ) ;
            
          }
          
          for (int k=0; k<noK_y; k++){
            
            dh_dbetay(j,k) = dh_dbetay(j,k) + trace( trans(ghp_gh)*chol_dLmat_dbetay.submat( j*noK_yx, k*noK_yx, (j+1)*noK_yx-1, (k+1)*noK_yx-1 )*dh_detaxi ) ;
            
          }
          
        }
        aghq_grad_alpha_y = aghq_grad_alpha_y + w_exp_h*dh_dalphay ;
        aghq_grad_beta_y = aghq_grad_beta_y + w_exp_h*dh_dbetay ;
        
        for (int j=0; j<noJ_x; j++){
          
          for (int k=0; k<(max_cat_x-1); k++){
            
            dh_dalphax(j,k) = dh_dalphax(j,k) + trace( trans(ghp_gh)*chol_dLmat_dalphax.submat( j*noK_yx, k*noK_yx, (j+1)*noK_yx-1, (k+1)*noK_yx-1 )*dh_detaxi ) ;
            
          }
          
          for (int k=0; k<noK_x; k++){
            
            dh_dbetax(j,k) = dh_dbetax(j,k) + trace( trans(ghp_gh)*chol_dLmat_dbetax.submat( j*noK_yx, k*noK_yx, (j+1)*noK_yx-1, (k+1)*noK_yx-1 )*dh_detaxi ) ;
            
          }
          
        }
        aghq_grad_alpha_x = aghq_grad_alpha_x + w_exp_h*dh_dalphax ;
        aghq_grad_beta_x = aghq_grad_beta_x + w_exp_h*dh_dbetax ;
        
        //  Need to compute the function values.
        double h_val_im_gh = h_im_probitLink_fun(m,eta_i,xi_i,y_i,x_i,noL_y,noL_x,alpha_y,beta_y,alpha_x,beta_x,psi,tau_m,gamma_m,phi_m,mu_m,prop_all_m);
        
        double w_exp_h_gh = ghw(gh,0)*exp(h_val_im_gh) ;
        exp_h_val_im = exp_h_val_im + w_exp_h_gh ; 
        
      }
    
      //    The dependence due to factor scores.
      mat dph_dlatent = dexp_h_val_detaxi/exp_h_val ;
      if( account==1 ){
        for (int j=0; j<noK_yx; j++){
          
          dph_dlatent(j,0) = dph_dlatent(j,0) - 0.5*trace( inv_mode_Hess_etaxi*dHess_etaxi_dlatent.submat( 0, j*noK_yx, noK_yx-1, (j+1)*noK_yx-1 ) ) ;
          
        }
       
      }
      
      //  With respect to alpha_y
      //    Dependence between factor scores and parameters
      for (int j=0; j<noJ_y; j++) {
        
        int obsy_ij = y(i,j) ; //  y_in starts from 1.
        
        if( obsy_ij==1 ) {
          grad_alpha_y_im(j,obsy_ij-1) = grad_alpha_y_im(j,obsy_ij-1) + trace( trans(dlatent_dalphay.submat( j*noK_yx, obsy_ij-1, (j+1)*noK_yx-1, obsy_ij-1 ))*dph_dlatent ) ;
        }
        else if ( obsy_ij==noL_y(j) ) {
          grad_alpha_y_im(j,obsy_ij-1-1) = grad_alpha_y_im(j,obsy_ij-1-1) + trace( trans(dlatent_dalphay.submat( j*noK_yx, obsy_ij-1-1, (j+1)*noK_yx-1, obsy_ij-1-1 ))*dph_dlatent ) ;
        }
        else {
          grad_alpha_y_im(j,obsy_ij-1) = grad_alpha_y_im(j,obsy_ij-1) + trace( trans(dlatent_dalphay.submat( j*noK_yx, obsy_ij-1, (j+1)*noK_yx-1, obsy_ij-1 ))*dph_dlatent ) ;
          grad_alpha_y_im(j,obsy_ij-1-1) = grad_alpha_y_im(j,obsy_ij-1-1) + trace( trans(dlatent_dalphay.submat( j*noK_yx, obsy_ij-1-1, (j+1)*noK_yx-1, obsy_ij-1-1 ))*dph_dlatent ) ;
        }
        
      }
      grad_alpha_y_im = grad_alpha_y_im + aghq_grad_alpha_y/exp_h_val ;
      
      //  With respect to beta_y
      grad_beta_y_im = grad_beta_y_im + aghq_grad_beta_y/exp_h_val ;
      //    Dependence between factor scores and parameters
      for (int j=0; j<noJ_y; j++) {
        
        for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
          
          int s = beta_y_pos( j,jp+1 )-1 ;
          grad_beta_y_im(j,s) = grad_beta_y_im(j,s) + trace( trans(dlatent_dbetay.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ))*dph_dlatent ) ;
          
        }
        
        
        
      }
      
      //  With respect to alpha_x
      grad_alpha_x_im = grad_alpha_x_im + aghq_grad_alpha_x/exp_h_val ;
      //    Dependence between factor scores and parameters
      for (int j=0; j<noJ_x; j++) {
        
        int obsx_ij = x(i,j) ; //  y_in starts from 1.
        
        if( obsx_ij==1 ) {
          grad_alpha_x_im(j,obsx_ij-1) = grad_alpha_x_im(j,obsx_ij-1) + trace( trans(dlatent_dalphax.submat( j*noK_yx, obsx_ij-1, (j+1)*noK_yx-1, obsx_ij-1 ))*dph_dlatent ) ;
        }
        else if ( obsx_ij==noL_x(j) ) {
          grad_alpha_x_im(j,obsx_ij-1-1) = grad_alpha_x_im(j,obsx_ij-1-1) + trace( trans(dlatent_dalphax.submat( j*noK_yx, obsx_ij-1-1, (j+1)*noK_yx-1, obsx_ij-1-1 ))*dph_dlatent ) ;
        }
        else {
          grad_alpha_x_im(j,obsx_ij-1) = grad_alpha_x_im(j,obsx_ij-1) + trace( trans(dlatent_dalphax.submat( j*noK_yx, obsx_ij-1, (j+1)*noK_yx-1, obsx_ij-1 ))*dph_dlatent ) ;
          grad_alpha_x_im(j,obsx_ij-1-1) = grad_alpha_x_im(j,obsx_ij-1-1) + trace( trans(dlatent_dalphax.submat( j*noK_yx, obsx_ij-1-1, (j+1)*noK_yx-1, obsx_ij-1-1 ))*dph_dlatent ) ;
        }
        
      }
     
      //  With respect to beta_x
      grad_beta_x_im = grad_beta_x_im + aghq_grad_beta_x/exp_h_val ;
      //    Dependence between factor scores and parameters
      for (int j=0; j<noJ_x; j++) {
        
        for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
          
          int s = beta_x_pos( j,jp+1 )-1 ;
          grad_beta_x_im(j,s) = grad_beta_x_im(j,s) + trace( trans(dlatent_dbetax.submat( j*noK_yx, s, (j+1)*noK_yx-1, s ))*dph_dlatent ) ;
          
        }
        
      }
    
      double ell_im = log(exp_h_val_im) + 0.5*noK_yx*log(2) - 0.5*log(det(-mode_Hess_etaxi_im));
      L_i = L_i + exp(ell_im);
      
      grad_alpha_y = grad_alpha_y + grad_alpha_y_im*exp(ell_im);
      grad_beta_y = grad_beta_y + grad_beta_y_im*exp(ell_im);
      grad_alpha_x = grad_alpha_x + grad_alpha_x_im*exp(ell_im);
      grad_beta_x = grad_beta_x + grad_beta_x_im*exp(ell_im);
      
    }
    
    //alpha_y
    grad_alpha_y = grad_alpha_y/L_i;
    
    mat alp_y_temp = vectorise( grad_alpha_y,0) ;
    mat alp_y = zeros<mat>(n_alpha_y) ;
    for( int j=0; j<n_alpha_y; j++ ){
      alp_y(j,0) = alp_y_temp( alpha_y_pos(j)-1,0 ) ;
    }
    grad_alpha_y_all.col(i) = alp_y ;
    
    //beta_y
    grad_beta_y = grad_beta_y/L_i;
    //    Arrange the position.
    int y_pos = 0 ;
    for (int j=0; j<noJ_y; j++){
      for( int jp=0; jp<beta_y_pos(j,0); jp++ ){
        int s = beta_y_pos( j,jp+1 )-1 ;
        grad_beta_y_all(y_pos,i) = grad_beta_y( j,s ) ;
        y_pos ++ ;
      }
      
    }
    
    //alpha_x
    grad_alpha_x = grad_alpha_x/L_i;
    mat alp_x_temp = vectorise( grad_alpha_x,0) ;
    mat alp_x = zeros<mat>(n_alpha_x) ;
    for( int j=0; j<n_alpha_x; j++ ){
      alp_x(j,0) = alp_x_temp( alpha_x_pos(j)-1,0 ) ;
    }
    grad_alpha_x_all.col(i) = alp_x ;
    
    //beta_x
    grad_beta_x = grad_beta_x/L_i;
    //    Arrange the position.
    int x_pos = 0 ;
    for (int j=0; j<noJ_x; j++){
      for( int jp=0; jp<beta_x_pos(j,0); jp++ ){
        int s = beta_x_pos( j,jp+1 )-1 ;
        grad_beta_x_all(x_pos,i) = grad_beta_x( j,s ) ;
        x_pos ++ ;
      }
    }
  }
  return(join_cols(join_cols(grad_alpha_y_all,grad_beta_y_all),join_cols(grad_alpha_x_all,grad_beta_x_all)));
}

//[[Rcpp::export]]
List update_struct_aghq(arma::cube mode_eta_in, arma::cube mode_xi_in, arma::mat y, arma::mat x, arma::vec noL_y, arma::vec noL_x,arma::mat alpha_y, arma::mat beta_y, arma::mat alpha_x, arma::mat beta_x, arma::mat psi, arma::mat tau, arma::mat gamma, arma::mat phi, arma::mat mu, vec prop_all,  arma::mat ghp, arma::mat ghw){
  int py = y.n_cols;
  int px = x.n_cols;
  int k_eta = mode_eta_in.n_cols;
  int k_xi = mode_xi_in.n_cols;
  int noJ_x = beta_x.n_rows ;
  int noJ_y = beta_y.n_rows ;
  int noK_x = beta_x.n_cols ;
  int noK_y = beta_y.n_cols ;
  int noK_yx = noK_y + noK_x ;
  int max_cat_y = max( noL_y ) ;
  int max_cat_x = max( noL_x ) ;
  double pival = datum::pi ;
  mat psi_inv = inv(psi);
  int noGH=ghp.n_cols;
  int n_prop_all = prop_all.size();
  int ssn = x.n_rows ;
  double log_lik = 0;
  
  //Initiate integrals. Appxoximations with AGHQ
  mat f_dlat = zeros<mat>(ssn,n_prop_all);
  cube xi_trans_f_dlat = zeros<cube>(ssn,noK_x,n_prop_all);
  cube eta_trans_f_dlat = zeros<cube>(ssn,noK_y,n_prop_all);
  cube xixi_trans_f_dlat = zeros<cube>(ssn*noK_x,noK_x,n_prop_all);
  cube etaeta_trans_f_dlat = zeros<cube>(ssn*noK_y,noK_y,n_prop_all);
  cube etaxi_trans_f_dlat = zeros<cube>(ssn*noK_y,noK_x,n_prop_all);
  
  for(int i=0;i<ssn; i++){
    
    double L_i = 0;
    vec y_i = trans(y.submat(i,0,i,noJ_y-1));
    vec x_i = trans(x.submat(i,0,i,noJ_x-1));
    
    
    for(int m=0; m<n_prop_all; m++){
      
      vec tau_m = tau.submat(0,m,noK_y-1,m);
      mat gamma_m = gamma.submat(0,m*noK_x,noK_y-1,(m+1)*noK_x-1);
      mat phi_m = phi.submat(0,m*noK_x,noK_x-1,(m+1)*noK_x-1);
      mat phi_m_inv = inv(phi_m);
      vec mu_m = mu.submat(0,m,noK_x-1,m);
      double prop_all_m = prop_all(m);
      
      //double ell_im = 0.0 ;
      
      vec mode_xi_im = trans(mode_xi_in.slice(m).row(i));
      vec mode_eta_im = trans(mode_eta_in.slice(m).row(i));
      vec mode_lat_im = join_cols( mode_eta_im, mode_xi_im ) ;
      
      mat mode_Hess_etaxi_im = h_im_Hess_latent_probitLink_fun(m, mode_eta_im, mode_xi_im, y_i, x_i, noL_y, noL_x, alpha_y, beta_y, alpha_x, beta_x, psi, tau_m, gamma_m, phi_m, mu_m, prop_all_m);
      
      //mat mode_Hess_etaxi_im = hess_in.slice(m).submat(i*noK_yx,0,(i+1)*noK_yx-1,noK_yx-1);
      mat inv_mode_Hess_etaxi = inv(mode_Hess_etaxi_im);
      
      for(int i=0;i<noK_yx-1;i++){
        for(int j=i+1;j<noK_yx;j++){
          inv_mode_Hess_etaxi(i,j) = inv_mode_Hess_etaxi(j,i);
        }
      }
      
      for(int i=0;i<noK_yx;i++){
        for(int j=0;j<noK_yx;j++){
          inv_mode_Hess_etaxi(i,j) = my_round(inv_mode_Hess_etaxi(i,j),6);
        }
      }
      
      mat lmat_im = arma::chol( -1.0*inv_mode_Hess_etaxi, "lower") ;
     
      
      //  Start to compute the likelihood function in the adaptive quadrature.
      double exp_h_val_im = 0.0 ;
      mat xi_trans_f_dlat_im = zeros<mat>(1,noK_x);
      mat eta_trans_f_dlat_im = zeros<mat>(1,noK_y);
      mat xixi_trans_f_dlat_im = zeros<mat>(noK_x,noK_x);
      mat etaeta_trans_f_dlat_im = zeros<mat>(noK_y,noK_y);
      mat etaxi_trans_f_dlat_im = zeros<mat>(noK_y,noK_x);
      
      for( int gh=0; gh<noGH; gh++ ){
        
        //  Translate and dilate the quadrature points
        mat ghp_gh = ghp.col(gh) ;
        mat lat_i = ghp_gh ;
        
        mat lat_im_gh = sqrt(2.0)*lmat_im*ghp_gh + mode_lat_im ;
        
        mat eta_i = lat_im_gh.submat( 0, 0, noK_y-1, 0 ) ;
        mat xi_i = lat_im_gh.submat( noK_y, 0, noK_x+noK_y-1, 0 ) ;
        
        //  Need to compute the function values.
        double h_val_im_gh = h_im_probitLink_fun(m,eta_i,xi_i,y_i,x_i,noL_y,noL_x,alpha_y,beta_y,alpha_x,beta_x,psi,tau_m,gamma_m,phi_m,mu_m,prop_all_m);
        
        double w_exp_h_gh = ghw(gh,0)*exp(h_val_im_gh) ;
        exp_h_val_im = exp_h_val_im + w_exp_h_gh ; 
        xi_trans_f_dlat_im = xi_trans_f_dlat_im + trans(xi_i)*w_exp_h_gh;
        eta_trans_f_dlat_im = eta_trans_f_dlat_im + trans(eta_i)*w_exp_h_gh;
        xixi_trans_f_dlat_im = xixi_trans_f_dlat_im + xi_i*trans(xi_i)*w_exp_h_gh;
        etaeta_trans_f_dlat_im = etaeta_trans_f_dlat_im + eta_i*trans(eta_i)*w_exp_h_gh;
        etaxi_trans_f_dlat_im = etaxi_trans_f_dlat_im + eta_i*trans(xi_i)*w_exp_h_gh;
      }
      double ell_im = log(exp_h_val_im) + 0.5*noK_yx*log(2) - 0.5*log(det(-mode_Hess_etaxi_im));
      
      f_dlat(i,m) = exp(ell_im);
      double constant_local = exp(0.5*noK_yx*log(2) - 0.5*log(det(-mode_Hess_etaxi_im)));
      xi_trans_f_dlat.slice(m).submat(i,0,i,noK_x-1) = constant_local * xi_trans_f_dlat_im;
      eta_trans_f_dlat.slice(m).submat(i,0,i,noK_y-1) = constant_local * eta_trans_f_dlat_im;
      xixi_trans_f_dlat.slice(m).submat(i*noK_x,0,(i+1)*noK_x-1,noK_x-1) = constant_local * xixi_trans_f_dlat_im;
      etaeta_trans_f_dlat.slice(m).submat(i*noK_y,0,(i+1)*noK_y-1,noK_y-1) = constant_local * etaeta_trans_f_dlat_im;
      etaxi_trans_f_dlat.slice(m).submat(i*noK_y,0,(i+1)*noK_y-1,noK_x-1) = constant_local * etaxi_trans_f_dlat_im;
      
      L_i = L_i + exp(ell_im);
    }
    double ell_i = log(L_i);
    log_lik = log_lik + ell_i;
  }
  
  
  
  //Frequently occurring - the marginal joint density of y_i and x_i
  mat resp = zeros<mat>(ssn,n_prop_all);
  vec sum_f_dlat_comp = zeros<vec>(ssn);
  vec sum_f_dlat_subj = zeros<vec>(n_prop_all);
  vec n_eff = zeros<vec>(n_prop_all); //The effective number of observations in the respective components
  
  for(int m=0;m<n_prop_all;m++){
    sum_f_dlat_subj(m) = sum(f_dlat.col(m));
  }
  
  for(int i=0;i<ssn;i++){
    sum_f_dlat_comp(i) = sum(f_dlat.row(i));
    for(int m=0;m<n_prop_all;m++){
      resp(i,m) = f_dlat(i,m)/sum_f_dlat_comp(i);
    }
  }
  
  ///////////////
  //Start updating structural parameters with "closed form solutions"
  ///////////////////////////
  
  //Update prop_all
  mat psi_upd = zeros<mat>(noK_y,noK_y);
  mat tau_upd = zeros<mat>(noK_y,n_prop_all);
  mat gamma_upd = zeros<mat>(noK_y,n_prop_all*noK_x);
  mat phi_upd = zeros<mat>(noK_x,n_prop_all*noK_x);
  mat mu_upd = zeros<mat>(noK_x,n_prop_all);
  vec prop_all_upd = zeros<vec>(n_prop_all); 
  
  for(int m=0;m<n_prop_all;m++){
    n_eff(m) = sum(resp.col(m));
  }
  prop_all_upd = n_eff/ssn;
  
  //mat psi_part = zeros<mat>(noK_y,noK_y);   //Some things that are unique for psi
  for(int m=0; m<n_prop_all;m++){
    mat sum_xixi_trans_m = zeros<mat>(noK_x,noK_x);
    mat sum_xi_trans_m = zeros<mat>(1,noK_x);
    
    mat gamma_m = gamma.submat(0,m*noK_x,noK_y-1,(m+1)*noK_x-1);
    mat tau_m = tau.submat(0,m,noK_y-1,m);
    mat mu_m = mu.submat(0,m,noK_x-1,m);
    
    mat tau_upd_m_tmp = zeros<mat>(noK_y,1);
    mat gamma_upd_m_tmp = zeros<mat>(noK_y,noK_x);
    mat mu_upd_m_tmp = zeros<mat>(noK_x,1);
    mat phi_upd_m_tmp = zeros<mat>(noK_x,noK_x);
    
    
    for(int i=0;i<ssn;i++){
      sum_xixi_trans_m = sum_xixi_trans_m +  xixi_trans_f_dlat.slice(m).submat(i*noK_x,0,(i+1)*noK_x-1,noK_x-1)/sum_f_dlat_comp(i);
      sum_xi_trans_m = sum_xi_trans_m + xi_trans_f_dlat.slice(m).submat(i,0,i,noK_x-1)/sum_f_dlat_comp(i);
      
      mat dtau_i = (trans(eta_trans_f_dlat.slice(m).submat(i,0,i,noK_y-1)) - gamma_m*trans(xi_trans_f_dlat.slice(m).submat(i,0,i,noK_x-1)))/sum_f_dlat_comp(i);
      tau_upd_m_tmp = tau_upd_m_tmp + dtau_i;
      mat dgamma_i = (etaxi_trans_f_dlat.slice(m).submat(i*noK_y,0,(i+1)*noK_y-1,noK_x-1) - tau_m*xi_trans_f_dlat.slice(m).submat(i,0,i,noK_x-1))/sum_f_dlat_comp(i);
      gamma_upd_m_tmp = gamma_upd_m_tmp + dgamma_i;
      mat dmu_i = trans(xi_trans_f_dlat.slice(m).submat(i,0,i,noK_x-1))/sum_f_dlat_comp(i);
      mu_upd_m_tmp = mu_upd_m_tmp + dmu_i;
      
      mat etaeta_trans_fdlat_im = etaeta_trans_f_dlat.slice(m).submat(i*noK_y,0,(i+1)*noK_y-1,noK_y-1);
      mat xi_trans_f_dlat_im = xi_trans_f_dlat.slice(m).submat(i,0,i,noK_x-1);
      mat eta_trans_f_dlat_im = eta_trans_f_dlat.slice(m).submat(i,0,i,noK_y-1);
      mat xixi_trans_f_dlat_im = xixi_trans_f_dlat.slice(m).submat(i*noK_x,0,(i+1)*noK_x-1,noK_x-1);
      mat etaeta_trans_f_dlat_im = etaeta_trans_f_dlat.slice(m).submat(i*noK_y,0,(i+1)*noK_y-1,noK_y-1);
      mat etaxi_trans_f_dlat_im = etaxi_trans_f_dlat.slice(m).submat(i*noK_y,0,(i+1)*noK_y-1,noK_x-1);
      psi_upd = psi_upd + (etaeta_trans_f_dlat_im  - trans(eta_trans_f_dlat_im)*trans(tau_m) -tau_m*eta_trans_f_dlat_im -  etaxi_trans_f_dlat_im*trans(gamma_m) - gamma_m*trans(etaxi_trans_f_dlat_im) + tau_m*trans(tau_m)*f_dlat(i,m)      +      tau_m*xi_trans_f_dlat_im*trans(gamma_m)      +      gamma_m*trans(xi_trans_f_dlat_im)*trans(tau_m) + gamma_m*xixi_trans_f_dlat_im*trans(gamma_m) )/sum_f_dlat_comp(i);
      
    }
    
    tau_upd_m_tmp = tau_upd_m_tmp/n_eff(m);
    gamma_upd_m_tmp = gamma_upd_m_tmp*inv(sum_xixi_trans_m);
    mu_upd_m_tmp = mu_upd_m_tmp/n_eff(m);
    
    tau_upd.col(m) = tau_upd_m_tmp ;
    gamma_upd.submat(0,m*noK_x,noK_y-1,(m+1)*noK_x-1) = gamma_upd_m_tmp;
    mu_upd.col(m) = mu_upd_m_tmp;
    phi_upd.submat(0,m*noK_x,noK_x-1,(m+1)*noK_x-1) = mu_m*trans(mu_m) + 1/n_eff(m)*(sum_xixi_trans_m - mu_m*sum_xi_trans_m  - trans(sum_xi_trans_m)*trans(mu_m));
  }
  psi_upd = psi_upd/ssn;
  
  
  
  
  return Rcpp::List::create(
    Rcpp::Named("prop_all_upd") = prop_all_upd,
    Rcpp::Named("tau_upd") = tau_upd,
    Rcpp::Named("mu_upd") = mu_upd,
    Rcpp::Named("gamma_upd") = gamma_upd,
    Rcpp::Named("phi_upd") = phi_upd,
    Rcpp::Named("psi_upd") = psi_upd
  ) ;
}  
