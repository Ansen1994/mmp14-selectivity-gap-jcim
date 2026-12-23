x <- c(0,0.1384,0,0.0162,0.0127,0.0507,0.0079,0.1672,0.2624)
grp <- c("No","Yes","No","No","Yes","No","No","Yes","Yes")
n1 <- sum(grp=="Yes"); idx1 <- which(grp=="Yes")
cliff <- function(a,b){ s <- outer(a,b,"-"); (sum(s>0)-sum(s<0))/(length(a)*length(b)) }
set.seed(1)
boot <- vapply(1:200, function(k){
  a <- x[sample(idx1,n1,TRUE)]
  bb <- x[sample(setdiff(seq_along(x), idx1), length(x)-n1, TRUE)]
  c(mean(a)-mean(bb), cliff(a,bb))
}, numeric(2))
cat("dim", dim(boot), "\n"); print(summary(boot[1,])); print(summary(boot[2,]))
