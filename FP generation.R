fpset_new <- fpset_test[pred == 1,]
res <- res[pred == 1]
ind <- c(ind, test_ind)
fpset <- rbind(fpset, fpset_new)
result <- c(result, res)

history <- model %>% fit(
  fpset_new, res,
  batch_size = 100,
  epochs = 50,
  validation_split = 0.5
)

ind <- c(ind, test_ind)
