source("scripts/omics_signals.R")
cells <- data.frame(sample=c("A","A","B","B","C","C","D"), cell_type=c("x","y","x","y","x","y","x"))
tab <- data.frame(source="x", target="y", ligand_complex="p", receptor_complex="q_r", rank=0)
z <- interaction_support(cells,list(A=tab,B=tab[0,]),"x","y","p","q_r","rank",1)
stopifnot(identical(z$status, c("returned","not_returned","no_result","too_few_cells")),
          z$value[1] == 0, all(is.na(z$value[-1])))
x <- rbind(a=c(2,3,0,5), b=c(3,-1,6,1))
colnames(x) <- letters[1:4]
net <- data.frame(source="T",target=c("a","c","d"), weight=c(1,-1,2))
forward <- signed_activity(x, net, 3)
rev <- signed_activity(x, transform(net,weight = -weight), 3)
thin <- signed_activity(x[,-1],net,3)
stopifnot(isTRUE(all.equal(forward$scores,-rev$scores)),
          thin$coverage["T","measured"] == 2, ncol(thin$scores) == 0,
          inherits(try(signed_activity(x, rbind(net,net),3),silent=TRUE),"try-error"))
cat("Signed activity and interaction coverage passed.\n")
