options(informed_em.run=FALSE)
source(if(file.exists("simulation/run_simulation.R"))"simulation/run_simulation.R"else"script/informed_em/run_simulation.R")
equal <- function(a,b)stopifnot(isTRUE(all.equal(a,b,tolerance=1e-9,check.attributes=FALSE)))
equal(spiked_start(.52)[9],.52);equal(spiked_start(.52)[-9],rep(.03,16))
truths<-truth_scenarios()
for(p in truths) {equal(sum(p),1);equal(p[9],.5)}
equal(truths$dominant15[17],.15);equal(truths$recessive10[1],.10)
equal(truths$dominant15_recessive10[c(1,17)],c(.10,.15))
for(scan in batch_plan(CONFIG))equal(sort(unlist(scan,use.names=FALSE)),seq_len(CONFIG$n_genes))
S<-c(4,rep(0,16));counts<-c(0,2,rep(0,15))
x<-count_update(S,counts,2,.5);equal(x/sum(x),c(.8,.2,rep(0,15)))

# Exact contraction: SQUAREM must accelerate the same damped sufficient-count
# map and count every objective/stabilization call, on the same gene batch.
target<-seq_len(17)/sum(seq_len(17));calls<-list()
evaluate<-function(w,indices) {
  calls[[length(calls)+1L]]<<-indices
  list(counts=length(indices)*4*(.8*w+.2*target),objective=-sum((w-target)^2))
}
start<-4*spiked_start(.52);ans<-squarem_batch(evaluate,start,c(1L,3L),.8)
equal(ans$S/sum(ans$S),target)
stopifnot(ans$accepted,ans$calls==length(calls),ans$calls==5,
  all(vapply(calls,identical,logical(1),c(1L,3L))))
# Safeguard refusal: the trial's objective is deliberately worse than the two
# ordinary steps. Fall back to an evaluated ordinary damped state.
calls<-0L
bad<-function(w,indices) {
  calls<<-calls+1L
  list(counts=length(indices)*4*(.8*w+.2*target),objective=if(calls>=4)-1e6 else -sum((w-target)^2))
}
ans<-squarem_batch(bad,start,c(1L,3L),.8)
stopifnot(!ans$accepted,ans$calls==5)
one<-.2*start+.8*4*(.8*spiked_start(.52)+.2*target)
two<-.2*one+.8*4*(.8*one/sum(one)+.2*target)
equal(ans$S,two)
cat("PASS: priors, truth scenarios, batches, unnormalized count averaging,\n",
    "SQUAREM contraction, fixed batches, fitting-cost accounting and objective rejection.\n")
