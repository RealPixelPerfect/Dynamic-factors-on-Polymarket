library(data.table)
library(dplyr)
library(tidyr)
library(dfms)
library(forecast)
library(plotly)

# =========================
# LOAD DATA
# =========================

dt_raw <- fread("geopolitics/geopolitics_b6h.csv")
dt2_raw <- fread("popularity/popularity_b6h.csv")

datetime <- as.POSIXct(dt_raw$datetime)

#End of May 2026 using the given dataset
train_end <- 248

# =========================
# SPLIT RAW DATA
# =========================

geo_train <- dt_raw[1:train_end]
geo_test  <- dt_raw[(train_end+1):nrow(dt_raw)]

pop_train <- dt2_raw[1:train_end]
pop_test  <- dt2_raw[(train_end+1):nrow(dt2_raw)]

datetime_train <- datetime[1:train_end]
datetime_test  <- datetime[(train_end + 1):length(datetime)]

# =========================
# LOGIT TRANSFORM
# =========================

prep_matrix <- function(df) {
  m <- df %>%
    dplyr::select(-id, -datetime) %>%
    as.matrix()
  
  log(m / (1 - m))
}

X_geo_train <- prep_matrix(geo_train)
X_geo_test  <- prep_matrix(geo_test)

X_pop_train <- prep_matrix(pop_train)
X_pop_test  <- prep_matrix(pop_test)

# =========================
# ESTIMATE DFMs ON TRAIN ONLY
# =========================

model_geo <- DFM(X_geo_train, r = 5)
model_pop <- DFM(X_pop_train, r = 2)

Lambda_geo <- model_geo$C
Lambda_pop <- model_pop$C

# =========================
# TRAIN FACTORS
# =========================

F_geo_train <- as.matrix(
  as.data.frame(model_geo,
                method="qml",
                pivot="wide")[,-1]
)

F_pop_train <- as.matrix(
  as.data.frame(model_pop,
                method="qml",
                pivot="wide")[,-1]
)

# Choose popularity factor (check Lambda_pop for this)
Lambda_pop
y_train

y_train <- F_pop_train[,1]

# =========================
# PROJECT TEST OBSERVATIONS
# USING TRAINING LOADINGS
# =========================

project_factors <- function(X, Lambda, mean_vec){
  
  X_centered <- sweep(
    X,
    2,
    mean_vec,
    "-"
  )
  
  X_centered %*%
    Lambda %*%
    solve(crossprod(Lambda))
}

geo_mean <- colMeans(X_geo_train)

F_geo_test <- project_factors(
  X_geo_test,
  Lambda_geo,
  geo_mean
)

pop_mean <- colMeans(X_pop_train)

F_pop_test <- project_factors(
  X_pop_test,
  Lambda_pop,
  pop_mean
)

y_test <- F_pop_test[,1]

# =========================
# CREATE LAGS
# =========================

F_geo_lag_train <- F_geo_train[-nrow(F_geo_train),]

y_train <- y_train[-1]

# name factors (could be removed)
colnames(F_geo_lag_train) <- paste0(
  "geo_factor_",
  1:ncol(F_geo_lag_train)
)

colnames(F_geo_test) <- paste0(
  "geo_factor_",
  1:ncol(F_geo_test)
)

# =========================
# SUBSET SELECTION
# TRAINING ONLY
# =========================

compare_arx_subsets <- function(
    y,
    x_reg,
    arima_order=c(1,0,0)
){
  
  p <- ncol(x_reg)
  
  results <- list()
  models <- list()
  
  idx <- 1
  
  
  for(k in 1:p){
    
    subsets <- combn(
      p,
      k,
      simplify=FALSE
    )
    
    
    for(cols in subsets){
      
      x_sub <- x_reg[,cols,drop=FALSE]
      
      
      fit <- tryCatch(
        
        Arima(
          y,
          order=arima_order,
          xreg=x_sub
        ),
        
        error=function(e) NULL
        
      )
      
      
      if(!is.null(fit)){
        
        
        results[[idx]] <- data.frame(
          
          subset_size=k,
          
          columns=paste(
            colnames(x_reg)[cols],
            collapse=","
          ),
          
          AIC=AIC(fit),
          
          BIC=BIC(fit)
          
        )
        
        
        models[[idx]] <- fit
        
        idx <- idx+1
        
      }
      
    }
    
  }
  
  
  results_df <- do.call(
    rbind,
    results
  )
  
  
  best_idx <- which.min(
    results_df$AIC
  )
  
  
  list(
    
    results=results_df[
      order(results_df$AIC),
    ],
    
    best_model=models[[best_idx]]
    
  )
  
}



# Run selection

res <- compare_arx_subsets(
  y=y_train,
  x_reg=F_geo_lag_train
)



# Best model summary

print(res$results)

summary(res$best_model)

# =========================
# BUILD TEST REGRESSORS
# =========================

F_geo_lag_test <- rbind(
  
  F_geo_train[nrow(F_geo_train),],
  
  F_geo_test
  
)

F_geo_lag_test <- F_geo_lag_test[-nrow(F_geo_lag_test),]

colnames(F_geo_lag_test) <- colnames(F_geo_lag_train)

# Select only factors chosen in training

selected_factors <- colnames(
  res$best_model$xreg
)


x_test <- F_geo_lag_test[
  ,
  selected_factors,
  drop=FALSE
]

# =========================
# FORECAST ARX
# =========================

forecast_arx <- forecast(
  res$best_model,
  xreg=x_test
)

accuracy(
  forecast_arx,
  y_test
)

# =========================
# NULL AR(1)
# =========================

fit_null <- Arima(
  y_train,
  order=c(1,0,0)
)


forecast_null <- forecast(
  fit_null,
  h=length(y_test)
)



accuracy(
  forecast_null,
  y_test
)

# =========================
# PLOT
# =========================

plot_df <- data.frame(
  
  datetime=datetime_test,
  
  actual=y_test,
  
  ARX=as.numeric(
    forecast_arx$mean
  ),
  
  Null=as.numeric(
    forecast_null$mean
  )
  
)



plot_ly(
  plot_df,
  x=~datetime
) %>%
  
  add_lines(
    y=~actual,
    name="Observed"
  ) %>%
  
  add_lines(
    y=~ARX,
    name="ARX"
  ) %>%
  
  add_lines(
    y=~Null,
    name="AR(1) null",
    line=list(
      dash="dash"
    )
  ) %>%
  
  layout(
    title="Out-of-sample prediction: Geopolitical factors vs AR(1)",
    xaxis=list(
      title="Datetime",
      rangeslider=list(
        visible=TRUE
      )
    ),
    yaxis=list(
      title="Popularity factor"
    )
  )

