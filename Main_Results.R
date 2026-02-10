#contains the replication results from the main draft
library(mvtnorm)
library(readr)
library(dplyr)
library(quantreg)
library(broom)
library(scales)
library(maps)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)
library(gtable)
library(evgam)
library(esback)
library(esreg)
library(sandwich)
load("lonlat.rData")
source('hac_qr_fn.R')
ker <- 1
##some helper functions
#Two-step short-Fall Expected Regression Helper 
Z_loss <- function(X, Y, alpha) {
  n <- nrow(X)
  beta <- coef(rq.fit(x= X, y= Y, tau = alpha, method = "pfn"))
  I <- as.numeric(Y <= X %*% beta) #indicator function
  Z <- (I * Y - (I - alpha) * X %*% beta)/alpha
  return(Z)
}
theta_fit <- function(X, Y, upper_tail = FALSE,tau,fun = Z_loss) {
  if (upper_tail == TRUE) {
    X <- -X
    Y <- -Y
    alpha = 1-tau
  }
  else{
    alpha = tau
  }
  
  Z_loss_vector <- fun(X, Y, alpha)
  joint_model <- lm(Z_loss_vector ~ X - 1) #remove intercept.
  theta <- coef(joint_model)
  return(theta)
  
}
#get Confidence Interval for theta
theta_CI <- function(X, Y,upper_tail = FALSE, tau, method = 'ind') {
  theta_hat <- theta_fit(X,Y,upper_tail,tau,Z_loss)
  if (upper_tail == TRUE) {
    X <- -X
    Y <- -Y
    alpha = 1-tau
  }
  else{
    alpha = tau
  }
  n <- nrow(X)
  rq_model <- rq.fit(x= X, y= Y, tau = alpha, method = "pfn")
  beta_hat <- coef(rq_model)
  I <- as.numeric(Y<= X%*%beta_hat)
  residuals <- Y-X%*%beta_hat
  if(method == 'naive'){
    omega_hat <- residuals*I + alpha * (X %*% (beta_hat - theta_hat))
    Sigma_hat <- (1 / n) * t(X) %*% X
    Omega_hat <- (1 / n) * t(X)%*%diag(as.vector(omega_hat^2))%*%X
    sandwich_var <- solve(Sigma_hat) %*% Omega_hat %*% solve(Sigma_hat)
    #sandwich_var <- sandwich_oracle
    robust_se <- sqrt(diag(sandwich_var))/(sqrt(n))
    z_alpha <- qnorm(0.975)/alpha    #for significance level 0.05
    #z_alpha <- qnorm(0.975)
    pivot <- alpha*theta_hat/robust_se}
  else if(method %in% c('scl_N','ind','scl_sp')) {
    quant_residual <- Y - X%*%beta_hat
    V <- conditional_truncated_variance(y = quant_residual, x = X, approach = method)
    conditional_hetero <- V/alpha + (1 - alpha)/alpha*(X%*%beta_hat - X%*%theta_hat)^2
    Sigma_hat <- (1 / n) * t(X) %*% X
    Omega_hat <- (1 / n) * t(X)%*%diag(as.vector(conditional_hetero))%*%X
    sandwich_var <- solve(Sigma_hat) %*% Omega_hat %*% solve(Sigma_hat)
    robust_se <- sqrt(diag(sandwich_var))/(sqrt(n))
    #z_alpha <- qt(0.975,df = dim(X)[1] - dim(X)[2])
    z_alpha <- qnorm(0.975)
    pivot <- theta_hat/robust_se}
  else if(method %in% c("HC0", "HC1", "HC2", "HC3", "HC4")){
    pseudo_response <- I*residuals/alpha + X%*%beta_hat
    lm_obj <- lm(pseudo_response~X-1)
    sandwich_var <- vcovHC(lm_obj, type = method)
    robust_se <- sqrt(diag(sandwich_var))
    pivot <- theta_hat/robust_se
    z_alpha <- qnorm(0.975)
  }
  p_values <- 2*pnorm(abs(pivot), lower.tail = F)
  
  conf_intervals_lower <- theta_hat - z_alpha * robust_se
  conf_intervals_upper <- theta_hat + z_alpha * robust_se
  Std.errors <- robust_se
  conf_intervals <- cbind(conf_intervals_lower, conf_intervals_upper,p_values, Std.errors)
  
  return(conf_intervals)
}
#perform linear reg
LM_Process <- function(data_df, lonlat,variable, FDR = 0.05) {
  
  dataset_results <- data.frame(Location = character(), p_value = numeric(), 
                                Coefficient = numeric(), Significance = character(),
                                stringsAsFactors = FALSE)
  
  cols <- data_df|>dplyr::select(1:819)#dplyr::select data for all locations
  if(variable == "year"){
    k <- 2
  }else if(variable == "enso"){
    k <- 3
  }
  for (s_col in colnames(cols)) {
    model <- lm(data_df[[s_col]]~ year+enso, data = data_df)
    coef_summary <- summary(model)$coefficients
    if(!robust){sandwich_var <- vcovHC(model, type = "HC2")}else{sandwich_var <- NeweyWest(model, lag = 1, prewhite = FALSE)}
    robust_se <- sqrt(diag(sandwich_var))[k]
    var_estimate <- coef_summary[variable, "Estimate"]
    pivot <- var_estimate/robust_se
    z_alpha <- qnorm(0.975)
    var_pvalue <- 2*pnorm(abs(pivot),lower.tail = F)
    significance <- if (var_pvalue < 0.05) "Sig_at_005" else "Non_sig"
    
    dataset_results <- rbind(dataset_results, tibble(
      Location = s_col, p_value = var_pvalue, Coefficient = var_estimate,
      Significance = significance, Std = robust_se
    ))
  }
  dataset_results$pvalue_adj <- p.adjust(dataset_results$p_value, method = 'BH' )
  dataset_results$significance_adj <- ifelse(dataset_results$pvalue_adj < FDR, "Sig_BH", "Non_sig_BH")
  significant_results <- cbind(dataset_results, lonlat)
  return(significant_results)
}
#perform es reg
ES_Process <- function(data_df, lonlat, alpha, upper_tail,variable,FDR = 0.05,method = 'ind') {
  dataset_results <- data.frame(Model = character(),
                                Significance = character(),
                                CI_lower = numeric(),
                                CI_upper = numeric(),
                                Coefficient = numeric(),
                                p_value = numeric(),
                                stringsAsFactors = FALSE)
  
  if(variable == "year"){
    k <- 2
  }
  else if(variable == "enso"){
    k <- 3
  }
  
  cols <- data_df|>dplyr::select(1:819)
  for (s_col in colnames(cols)) {
    X <- model.matrix(~ year+enso, data_df) 
    Y <- data_df[[s_col]]
    
    suppressWarnings({
      coefficient <- theta_fit(X,Y,upper_tail,alpha)
      CI <- theta_CI(X, Y, upper_tail, alpha,method = method)})
    CI_lower = CI[k,1]
    CI_upper = CI[k,2]
    p_value = CI[k,3]
    
    significance <- ifelse(CI_lower<= 0 && CI_upper >= 0, "Non_sig", "Sig_at_005")
    dataset_results <- rbind(dataset_results, data.frame(
      Location = s_col, 
      Significance = significance,
      CI_lower = round(CI_lower,3),
      CI_upper = round(CI_upper,3),
      Coefficient = coefficient[k],
      P_value = p_value
    ))
  }
  dataset_results$pvalue_adj <- p.adjust(dataset_results$P_value, method = 'BH' )
  dataset_results$significance_adj <- ifelse(dataset_results$pvalue_adj < FDR, "Sig_BH", "Non_sig_BH")
  significant_results <- cbind(dataset_results, lonlat)
  
  return(significant_results)
}
#perform qr
QR_Process <- function(data_df, lonlat, alpha, upper_tail,variable,FDR = 0.05) {
  #Adjust the lag levels of temp and prcp to include more covariates
  dataset_results <- data.frame(Location = character(),
                                Significance = character(),
                                CI_lower = numeric(),
                                CI_upper = numeric(),
                                Coefficient = numeric(),
                                p_value = numeric(),
                                Std = numeric(),
                                stringsAsFactors = FALSE)
  
  if(variable == "year"){
    k <- 2
  } else if(variable == "enso"){
    k <- 3
  }
  cols <- data_df|>dplyr::select(1:819)
  for (s_col in colnames(cols)) {
    X <- model.matrix(~ year+enso, data_df)
    Y <- data_df[[s_col]]
    
    suppressWarnings({
      CI <- QR_fit(X, Y, upper_tail, alpha)})
    CI_lower <- CI[k,'lower bd']
    CI_upper <- CI[k,'upper bd']
    p_value <- CI[k,'Pr(>|t|)']
    std <- CI[k,'Std. Error']
    var_est <- CI[k, 'Value']
    
    significance <- ifelse(CI_lower<= 0 && CI_upper >= 0, "Non_sig", "Sig_at_005")
    dataset_results <- rbind(dataset_results, data.frame(
      Location = s_col, 
      Significance = significance,
      CI_lower = round(CI_lower,3),
      CI_upper = round(CI_upper,3),
      Coefficient = var_est,
      P_value = p_value,
      Std = std
    ))
  }
  dataset_results$pvalue_adj <- p.adjust(dataset_results$P_value, method = 'BH' )
  dataset_results$significance_adj <- ifelse(dataset_results$pvalue_adj < FDR, "Sig_BH", "Non_sig_BH")
  significant_results <- cbind(dataset_results, lonlat)
  
  return(significant_results)
}


#Sensitive Analysis
QR_fit <- function(X, Y, upper_tail = FALSE,tau) {
  if (upper_tail == TRUE) {
    X <- -X
    Y <- -Y
    alpha <- 1-tau
  }else{
    alpha <- tau
  }
  
  QR_model <- rq(Y~X-1, tau = alpha)
  bb<- summary(QR_model,se="ker",covariance=T)
  uhat <- QR_model$resid
  h <- (I(uhat<0)-alpha)
  #nt <- dim(X)[1]
  #meat <- (colSums(X*h)/sqrt(nt))%*%t(colSums(X*h)/sqrt(nt))
  #hac  <- list()
  #hac$cov <- (bb$Hinv*nt)%*%meat%*%(nt*bb$Hinv)/nt
  bw_obj <- band.new(yy=uhat,hh=h,xx=X,tau = alpha,nt = dim(X)[1],ng=1,dy=dim(X)[2],ker = ker,reg=1)
  band <- bw_obj$band
  hac <- hac.se(X,(alpha*(1-alpha)*bb$J),bb$Hinv,uhat,tau=alpha,nt = dim(X)[1],mt=band,ker)
  Value<-QR_model$coefficients
  Std.Error <- sqrt(diag(hac$cov))
  t_value <- Value/Std.Error
  P_value <- 2*pnorm(abs(t_value), lower.tail = F)
  lp <- Value  - 1.96*Std.Error
  up <- Value + 1.96*Std.Error
  tmp <- cbind(summary(QR_model,se = "ker")$coefficients, summary(QR_model)$coefficients[,c('lower bd', 'upper bd')])
  if(!robust){
    QR_Summary <- tmp
  }else{
    QR_Summary <- cbind(Value, Std.Error, t_value, P_value, lp, up)
    colnames(QR_Summary)<-colnames(tmp)
    #if temporal robust approach fails: switch to the default approach
    if(min(diag(hac$cov))<=0){
      QR_Summary<-tmp
    }
  }
  return(QR_Summary)
}


#Visualization
create_plot <- function(data, title,border_value) {
  color_scale <-c(0,0.125,0.25,0.43,0.5,0.57,0.75,0.875,1)
  states <- map_data('state')
  # Subset for significant points
  sig <- subset(data, significance_adj != 'Sig_BH')
  
  gg_temp <- ggplot(data, aes(x = lon, y = lat, fill = Coefficient)) +
    geom_tile(alpha = 1) +
    scale_fill_gradientn(
      colours = c(
        "#002c64", "#0065b0", "#0096c7", "#70b6cc", "#f8f8f8",
        "#ffa881", "#f55f4c", "#cf1128", "#7a001a"
      ),
      values = color_scale,
      limits = c(-border_value, border_value),
      guide = "none"
    ) +
    geom_polygon(
      data = states,
      aes(x = long, y = lat, group = group),
      color = "black", fill = NA, linetype = "dotted", linewidth = 0.75
    ) +
    # Add crosses for significant coefficients
    geom_point(data = sig, aes(x = lon, y = lat), shape = 4, size = 1.5, stroke = 0.7,color = 'grey25') +
    coord_fixed(1.3) +
    theme(
      legend.position = "none",
      panel.background = element_rect(fill = '#eeeeee', colour = "white"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.border = element_rect(colour = "#a7a7a6", fill = NA, linewidth = 1),
      legend.key.height = unit(1.2, 'cm'),
      legend.key.width = unit(10, "cm"),
      plot.title = element_text(size = 22)
    ) +
    ggtitle(title)
  
  return(gg_temp)
}
process_and_plot <- function(parameter,response,seasonal_data,border_value,FDR,method) {
  season_names <- c('Winter,', 'Spring,', 'Summer,', 'Autumn,', 'Whole Year,')
  # Initialize a counter for plot indexing
  temp_plots <- list()
  plot_index <- 1 
  
  if(response == 'temp'){
    # Process with ES_Process at alpha = 0.1
    for (i in seq_along(seasonal_data)) {
      name <- names(seasonal_data)[i]
      season <- season_names[i]
      results <- ES_Process(seasonal_data[[i]], lonlat, 0.1, FALSE, parameter,FDR = FDR,method = method)
      num_sig <- sum(results$significance_adj == "Sig_BH")
      plot_title <- paste("(", letters[plot_index], ")", season, "ES(0.1),", num_sig)
      temp_plots[[plot_index]] <- create_plot(results, plot_title,border_value = border_value)
      plot_index <- plot_index + 1
    }
    
    #Process with QR_Process at alpha = 0.1
    for (i in seq_along(seasonal_data)) {
      name <- names(seasonal_data)[i]
      season <- season_names[i]
      results <- QR_Process(data_df = seasonal_data[[i]], lonlat = lonlat, alpha = 0.1, upper_tail = F, variable = parameter,FDR = FDR)
      num_sig <- sum(results$significance_adj == "Sig_BH")
      plot_title <- paste("(", letters[i+5], ")", season, "QR(0.1),", num_sig)
      temp_plots[[plot_index]] <- create_plot(results, plot_title,border_value = border_value)
      plot_index <- plot_index + 1
    }
    
    # Process with LM_Process
    for (i in seq_along(seasonal_data)) {
      name <- names(seasonal_data)[i]
      season <- season_names[i]
      results <- LM_Process(seasonal_data[[i]], lonlat, parameter,FDR = FDR)
      num_sig <- sum(results$significance_adj == "Sig_BH")
      plot_title <- paste("(", letters[i+10], ")", season,"LM,", num_sig)
      temp_plots[[plot_index]] <- create_plot(results, plot_title,border_value = border_value)
      plot_index <- plot_index + 1
    }
    
    #Process with QR_Process at alpha = 0.9
    for (i in seq_along(seasonal_data)) {
      name <- names(seasonal_data)[i]
      season <- season_names[i]
      results <- QR_Process(data_df = seasonal_data[[i]], lonlat = lonlat, alpha = 0.9, upper_tail = T, variable = parameter,FDR = FDR)
      num_sig <- sum(results$significance_adj == "Sig_BH")
      plot_title <- paste("(", letters[i+15], ")", season, "QR(0.9),", num_sig)
      temp_plots[[plot_index]] <- create_plot(results, plot_title,border_value = border_value)
      plot_index <- plot_index + 1
    }
    
    
    
    # Process with ES_Process at alpha = 0.9
    for (i in seq_along(seasonal_data)) {
      name <- names(seasonal_data)[i]
      season <- season_names[i]
      results <- ES_Process(seasonal_data[[i]], lonlat, 0.9, TRUE, parameter,FDR = FDR,method = method)
      num_sig <- sum(results$significance_adj == "Sig_BH")
      plot_title <- paste("(", letters[i+20], ")", season, "ES(0.9),", num_sig)
      temp_plots[[plot_index]] <- create_plot(results, plot_title,border_value = border_value)
      plot_index <- plot_index + 1
    }}else if (response == 'prcp'){
      
      
      # Process with LM_Process
      for (i in seq_along(seasonal_data)) {
        name <- names(seasonal_data)[i]
        season <- season_names[i]
        results <- LM_Process(seasonal_data[[i]], lonlat, parameter,FDR = FDR)
        num_sig <- sum(results$significance_adj == "Sig_BH")
        plot_title <- paste("(", letters[plot_index], ")", season,"LM,", num_sig)
        temp_plots[[plot_index]] <- create_plot(results, plot_title, border_value = border_value)
        plot_index <- plot_index + 1
      }
      
      #Process with QR_Process at alpha = 0.9
      for (i in seq_along(seasonal_data)) {
        name <- names(seasonal_data)[i]
        season <- season_names[i]
        results <- QR_Process(data_df = seasonal_data[[i]], lonlat = lonlat, alpha = 0.9, upper_tail = T, variable = parameter,FDR = FDR)
        num_sig <- sum(results$significance_adj == "Sig_BH")
        plot_title <- paste("(", letters[i+5], ")", season, "QR(0.9),", num_sig)
        temp_plots[[plot_index]] <- create_plot(results, plot_title,border_value = border_value)
        plot_index <- plot_index + 1
      }
      
      # Process with ES_Process at alpha = 0.9
      for (i in seq_along(seasonal_data)) {
        name <- names(seasonal_data)[i]
        season <- season_names[i]
        results <- ES_Process(seasonal_data[[i]], lonlat, 0.9, TRUE, parameter,FDR = FDR,method = method)
        num_sig <- sum(results$significance_adj == "Sig_BH")
        plot_title <- paste("(", letters[i+10], ")", season, "ES(0.9),", num_sig)
        temp_plots[[plot_index]] <- create_plot(results, plot_title, border_value = border_value)
        plot_index <- plot_index + 1
      }
      
    }
  
  return(temp_plots)
}





##main function
ES_full_plot <- function(start_year, end_year, response, covariate, border_value, legend_spec = T,FDR = 0.05,method = 'ind'){
  #response = temp or prcp
  #covariate = year or enso
  #upper tail = F corresponds to alpha = 0.1 corresponds to negate = F
  #upper tail = T corresponds to alpha = 0.9 corresponds to negate = T
  
  #data preparation
  set.seed(123)
  load("lonlat.rData")
  if(response == 'temp'){
    load('tpr_enso_nao.rData')
    data_temp <- tpr_enso_nao
  }else if(response == 'prcp'){load('tpe_dat.rData'); data_temp <- tpe_dat}
  
  start.index <- which(data_temp$y == start_year-1 & data_temp$m == 12)
  end.index <- which(data_temp$y == end_year & data_temp$m == 11)
  data_temp<-data_temp[start.index:end.index,]
  
  data_temp<-
    data_temp|>
    mutate(year = ifelse(m == 12, y + 1, y)) #rejoin Dec from previous year to next year winter
  
  # remove irrelevant variables,only show temp data
  data<-data_temp %>%
    ungroup()|>
    dplyr::select(3:823,"year")
  
  seasonal_data <- list(
    Winter = data %>% dplyr::filter(season == 1),
    Spring = data %>% dplyr::filter(season == 2),
    Summer = data %>% dplyr::filter(season == 3),
    Autumn = data %>% dplyr::filter(season == 4),
    "Whole Year" = data
  )
  
  df <- data.frame(
    x = runif(100, -100, 100),
    y = runif(100, -50, 50),
    coef = rnorm(100, 0, border_value)  
  ) 
  color_scale <-c(0,0.125,0.25,0.43,0.5,0.57,0.75,0.875,1)
  states <- map_data('state')
  plots<-process_and_plot(covariate,response,seasonal_data = seasonal_data,border_value = border_value,FDR = FDR,method = method)
  
  
  legend_temp <-
    ggplot(df, aes(x, y, fill = coef)) +
    geom_tile() +
    scale_fill_gradientn(
      limits = c(-border_value, border_value),
      colours = c(
        "#002c64",
        "#0065b0",
        "#0096c7",
        "#70b6cc",
        "#f8f8f8",
        "#ffa881",
        "#f55f4c",
        "#cf1128",
        "#7a001a"
      ),
      values = color_scale,
      guide = "colourbar"
    )+guides(fill = guide_colorbar(title = "Coefficient", 
                                   title.position = "left",
                                   title.vjust = 0.65,
                                   title.theme = element_text(size = 15)))+
    theme(
      legend.position = "bottom",
      legend.key.height = unit(1.2, 'cm'),
      legend.key.width = unit(9.5, "cm"),
      legend.text = element_text(size = 15)
    )
  
  gt <- ggplotGrob(legend_temp)
  legend<- gtable_filter(gt, "guide-box")
  
  #row_num <- 3*(response == 'temp') + 2*(response == 'prcp')
  ratio <- c(1,1,1,1,1)*(response == 'temp') + c(1,1,1,1e-5,1e-5)*(response == 'prcp')
  combined_plot <- plot_grid(plotlist = plots, 
                             align = 'hv', nrow = 5, ncol = 5, rel_heights = ratio)
  if(legend_spec){
    final_plot <- plot_grid(
      combined_plot, 
      legend,          
      nrow = 2,       
      rel_heights = c(1.5, 0.2))+
      theme(plot.margin = unit(c(0.8, 0.2, 0.8, 0.2), "cm"))}else{
        final_plot <- combined_plot
      }
  
  file_title <- paste0(method,'_Response_',response,'_Covariate_',covariate, '_Start_',start_year,'_End_',end_year,'.pdf')
  graph_height <- 18*(response == 'temp'&legend_spec) + 16*(response == 'temp'& (!legend_spec) ) + 11*(response == 'prcp' & legend_spec)+9*(response == 'prcp' &(!legend_spec))
  ggsave(file_title, final_plot, width = 25, height = graph_height, device = "pdf",limitsize = FALSE)
  
}

#Implementations
#F3
med <- 'scl_sp'
robust <- 1
ES_full_plot(1950,2015,'temp','year', 0.3, T,FDR = 0.2,method = med)
#F4
ES_full_plot(1950,2015,'prcp','year', 0.3, T,FDR = 0.2,method = med)
#F51
ES_full_plot(1950,1975,'temp','year', 0.6, F,FDR = 0.2,method = med)
#F52
ES_full_plot(1990,2015,'temp','year', 0.6, T,FDR = 0.2,method = med)
#F6
ES_full_plot(1950,2015,'temp','enso', 6, T,FDR = 0.2,method = med)#
#F7
ES_full_plot(1950,2015,'prcp','enso', 10, T,FDR = 0.2,method = med)
#F81
ES_full_plot(1950,1975,'temp','enso', 6, F,FDR = 0.2,method = med)
#F82
ES_full_plot(1990,2015,'temp','enso', 6, T,FDR = 0.2,method = med)
#F91
ES_full_plot(1950,1975,'prcp','enso', 12, F,FDR = 0.2,method = med)
#F92
ES_full_plot(1990,2015,'prcp','enso', 12, T,FDR = 0.2,method = med)












