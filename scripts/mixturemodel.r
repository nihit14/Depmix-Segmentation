#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)

# Libraries requirment
library(depmixS4)
library(gamlss)
library(RColorBrewer)
# Setting the output directory and filename

output = dirname(args[1])
#temp_name = strsplit(basename(args[1]),split="_")
#file_name = paste(unlist(temp_name)[1:6],collapse="_")
temp_name = args[4] 
file_name = paste(temp_name,"_50KbS",sep="")

# Prepare the data for the mixture model 
b = read.table(args[1],header=TRUE)
n_states = as.integer(args[2])
histone_marks_number = as.integer(args[3])
b$smooth.cov = round(b$smooth.cov)
b$smooth.meth = round(b$smooth.meth)
b$smooth.failure = b$smooth.cov - b$smooth.meth
print("Dimension of the final pruned matrix: ")
dim(b)
# extracting the test set and train set
# train-set
a = b[(b$chr ==1 ),]
print("Dimension of training matrix: ")
dim(a)
# test-set 
c = b[(b$chr !=1 ),]
print("Dimension of test matrix: ")
dim(c)

###  Implementation of the zero inflated distribution 

# define a response class which only contains the standard slots, no additional slots
setClass("zeronegbinom", contains="response")

# define a generic for the method defining the response class
setGeneric("zeronegbinom", function(y, pstart = NULL, fixed = NULL, ...) standardGeneric("zeronegbinom"))

 
 
setMethod("zeronegbinom", signature(y="ANY"), function(y,pstart=NULL,fixed=NULL,mu.link="log",sigma.link="log",nu.link = "logit",...) 
	{
		y <- matrix(y,length(y))
		x <- matrix(1)
		parameters <- list()
		npar <- 3
		if(is.null(fixed)) fixed <- as.logical(rep(0,npar))
		if(!is.null(pstart))
		{
			if(length(pstart)!=npar) stop("length of 'pstart' must be ",npar)
			parameters$mu <- log(pstart[1])
			parameters$sigma <- log(pstart[2])
			parameters$nu <- log(pstart[3]/(1-pstart[3]))
		}
		mod <- new("zeronegbinom",parameters=parameters,fixed=fixed,x=x,y=y,npar=npar)
		mod
	}
)
setMethod("show","zeronegbinom",function(object) 
	{
		cat("Model of type zeronegbinom (see ?gamlss for details) \n")
		cat("Parameters: \n")
		cat("mu: ", object@parameters$mu, "\n")
		cat("sigma: ", object@parameters$sigma, "\n")
		cat("nu: ", object@parameters$nu, "\n")
	}
)
setMethod("dens","zeronegbinom", function(object,log=FALSE) 
	{
		dZINBI(object@y, mu = exp(predict(object)),
		sigma = exp(object@parameters$sigma), nu = 1/(1+exp(-object@parameters$nu)), log = log)
	}
)
setMethod("getpars","response", function(object,which="pars",...) 
	{
		switch(which,
		"pars" = 
		{
			parameters <- numeric()
			parameters <- unlist(object@parameters)
			pars <- parameters
			makeDepmix
		},
		"fixed" = 
		{
			pars <- object@fixed
		}
		)
		return(pars)
	}
)

setMethod("setpars","zeronegbinom", function(object, values, which="pars", ...) 
	{
		npar <- npar(object)
		if(length(values)!=npar) stop("length of 'values' must be",npar)
		# determine whether parameters or fixed constraints are being set
		nms <- names(object@parameters)
		switch(which,
		"pars"= 
		{
			object@parameters$mu <- values[1]
			object@parameters$sigma <- values[2]
			object@parameters$nu <- values[3]
		},
		"fixed" = 
		{
			object@fixed <- as.logical(values)
		}
		)
		names(object@parameters) <- nms
		return(object)
	}
)
setMethod("fit","zeronegbinom",function(object,w) 
	{	
		if(missing(w)) w <- NULL
		y <- object@y
		fit <- gamlss(y~1,weights=w,family=ZINBI(),
		control=gamlss.control(n.cyc=150,trace=FALSE),
		mu.start=exp(object@parameters$mu),
		sigma.start=exp(object@parameters$sigma),
		nu.start=1/(1+exp(-object@parameters$nu)))
		pars <- c(fit$mu.coefficients,fit$sigma.coefficients,fit$nu.coefficients)
		object <- setpars(object,pars)
		object
	}
)
setMethod("predict","zeronegbinom", function(object) 
	{
		ret <- object@parameters$mu
		return(ret)
	}
)



## Making the model using the implemented distribution. Model is accordint to Depmix 2-D list. First loop runs over number of states (1:number of states) whereas the 
# Second for loop runs over the number of histone marks + 1 (DNA methylation data). Column considered in zeronegbinom are represented by x which is 3 + jth histone marks since 
# first three column in the matrix are the chr start end. Once second for loop runs over all the histone marks it runs once more for DNA methylation data 
# Lastly the whole loop repeats for the given number of states.

# Setting the parameters according to number of states
p_mu = seq(20,30,length.out=n_states)
p_sd = seq(1.2,1.3,length.out=n_states)
p_nu = seq(.55,.58,length.out=n_states)
p_bd = seq(8,12,length.out=n_states)
p_pstart = seq(.3,.5,length.out=n_states)

rModels=list()
for(i in 1:n_states){
 rModels[[i]]=list()
 	for(j in 1:(histone_marks_number+1)){
 		x = 3+j
 	if(j <= histone_marks_number){
 			rModels[[i]][[j]]=zeronegbinom(a[,x],pstart=c(p_mu[i],p_sd[i],p_nu[i]),data=a)
 		}
 	else{
 			rModels[[i]][[j]]=GLMresponse(cbind(a$smooth.meth,a$smooth.failure)~1,pstart=p_pstart[i],family=binomial(),bd=p_bd[i])
 		}
 	}
 }


# Intial transition matrix 
transition <- list()
for(i in 1:n_states){
	transition[[i]] <- transInit(~1,nstates=n_states,pstart=c(rep((1/n_states),n_states)),data=a) 
	}

# Intial parameters for the model
instart=c(rep((1/n_states),n_states))
inMod <- transInit(~1,ns=n_states,ps=instart,family=multinomial("identity"), data=data.frame(1))

# Setting the model
mod=makeDepmix(response=rModels,transition=transition,prior=inMod,homogeneous=F)
#save.image(file=paste(output,paste(file_name,".RData",sep=""),sep="/")) 
# Fitting the model 
fitmodel=fit(mod,emc=em.control(random.start=F))
# Saving the posterior probability 
train_model_posterior = posterior(fitmodel)
# Saving the state_sequence
train_model_states = train_model_posterior$state
summary(fitmodel)
# Prediciting on the test set. 
save.image(file=paste(output,paste(file_name,".RData",sep=""),sep="/"))
# Making the model using the implemented distribution. Model is according to Depmix 2-D list. First loop runs over number of states (1:number of states) whereas the 
# Second for loop runs over the number of histone marks + 1 (DNA methylation data). Column considered in zeronegbinom are represented by x which is 3 + jth histone marks since 
# first three column in the matrix are the chr start and end. Once second for loop runs over all the histone marks it runs once more for DNA methylation data 
# Lastly the whole loop repeats for the given number of states. 
qModels=list()
for(i in 1:n_states){
 qModels[[i]]=list()
 	for(j in 1:(histone_marks_number+1)){
 		x = 3+j
 	if(j <= histone_marks_number){
 			qModels[[i]][[j]]=zeronegbinom(c[,x],pstart=c(20,1.2,.55),data=c)
 		}
 	else{
 			qModels[[i]][[j]]=GLMresponse(cbind(c$smooth.meth,c$smooth.failure)~1,pstart=.3,family=binomial(),bd=8)
 		}
 	}
 }
# Intial transition matrix for test-set (same as trainset)
qtransition <- list()
for(i in 1:n_states){
	qtransition[[i]] <- transInit(~1,nstates=n_states,pstart=c(rep((1/n_states),n_states)),data=c) 
	}

# Intial parameters for the model

qinstart=c(rep((1/n_states),n_states))
qinMod <- transInit(~1,ns=n_states,ps=qinstart,family=multinomial("identity"), data=data.frame(1))

# Setting the model
qmod_1=makeDepmix(response=qModels,transition=qtransition,prior=qinMod,homogeneous=F)
qmod_1=setpars(qmod_1,getpars(fitmodel))
# predicting on the testmodel and storing
qpredmod=viterbi(qmod_1)
test_model_states = qpredmod$state



# Analyze the result of the run and then accordingly save the file to the matrix pruned_data and create a bedfile of it. 
a$state = train_model_states
c$state = test_model_states
bedfile = rbind(a,c)
bedfile$raw_meth_perc = bedfile$raw.meth/bedfile$raw.cov
bedfile$color=rep("255,0,0",dim(bedfile)[1])
bedfile$x=rep(".",dim(bedfile)[1])
cols_rgb = list()
getPalette = colorRampPalette(brewer.pal(9, "Paired")) 
cols = getPalette(n_states)
cols_rgb = lapply(cols,function(x) paste(as.vector(col2rgb(x)),collapse=","))
for(i in 1:n_states){
	bedfile$color[bedfile$state==i]=cols_rgb[[i]][1]	


}

bedfile = bedfile[,c("chr","start","end","state","x","chr","start","end","color")]
write.table(x=bedfile,file=paste(output,paste(file_name,"_segmentation_repeat.bed",sep=""),sep="/"),sep="\t",quote=FALSE,col.names=F,row.names=F)
#save.image(file=paste(output,paste(file_name,".RData",sep=""),sep="/")) 
quit()
