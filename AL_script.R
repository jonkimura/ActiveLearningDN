library(keras)
#fpsets object is a list of fingerprint matrices 500K x 1024 each for the ZINC library
#dt is a large data frame of actual docking scores for 10 million of compounds

model <- keras_model_sequential()
model %>%
  layer_dense(units = 1024, activation = "relu", input_shape = c(ncol(fpsets[[1]]))) %>%
  layer_dropout(rate = 0.6) %>%
  layer_dense(units = 512, activation = "relu", kernel_regularizer = regularizer_l2(l = 0.01)) %>%
  layer_dropout(rate = 0.6) %>%
  layer_dense(units = 128, activation = 'relu', kernel_regularizer = regularizer_l2(l = 0.005)) %>%
  layer_dropout(rate = 0.5) %>%
  layer_dense(units = 10, activation = 'relu', kernel_regularizer = regularizer_l2(l = 0.001)) %>%
  layer_dense(units = 1)

summary(model)

model %>% compile(
  loss = "mae",
  optimizer = optimizer_adam(lr = 0.0005)
)

result <- dt$V2[ind[1:1000000]]   # this is to select random 1M compound results
result[result > -5] <- -5         # processing the docking scores for training
result <- result + 5
#result <- rank(-result)/length(result)
summary(result)


history <- model %>% fit(
  rbind(fpsets[[1]], fpsets[[2]]), 
  result,
  batch_size = 30000,
  epochs = 100,
  validation_split = 0.5
) 