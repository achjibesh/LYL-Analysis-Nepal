# ==============================================================================
# Life table and life-years-lost functions
# Source: code provided by Prof. Vladimir Canudas-Romo (ANU School of Demography)
# Reproduced VERBATIM from the original analysis script - do not modify.
# Method: Andersen PK, Canudas-Romo V, Keiding N (2013); Andersen PK (2013).
# ==============================================================================

LifeTableMx <- function(mx, sex){
  N <- length(mx)
  ax <- rep(0.5,N)
  if(sex=="Male"){
    ax[1] <- ifelse(mx[1]<0.107, 0.045+mx[1]*2.684, 0.330)}
  if(sex=="Female"){
    ax[1] <- ifelse(mx[1]<0.107, 0.053+2.800*mx[1], 0.350)
  }
  
  qx <- mx/(1+(1-ax)*mx)
  qx[N] <- 1
  px<-1-qx
  
  lx <- numeric(N)
  lx <- 100000
  for(y in 1:(N-1)){
    lx[y+1] <- lx[y]*px[y]
  }
  lx[lx < 0] <- 0
  
  dx<-lx*qx
  
  Lx <- numeric(N)
  Lx[1:(N-1)] <- lx[2:N] + ax[1:(N-1)] * dx[1:(N-1)]
  Lx[N] <- ifelse(mx[N] > 0, lx[N]/mx[N], 0)
  
  Tx<-rev(cumsum(rev(Lx)))
  ex<-Tx/lx
  
  Age<-0:(N-1)
  ALL<-data.frame(Age,mx,ax,qx,lx,dx,Lx,Tx,ex)
  return(ALL)
}
RxiMatrix <- function(PP, Cum){
  # PP <- B
  # Cum <- 0
  
  NumC <- dim(PP)[2]
  NumR <- dim(PP)[1]
  G <- PP
  FD <- rowSums(PP)
  if (Cum == 1){
    G <- apply(G, 2, cumsum)
    FD <- cumsum(FD)
  }
  FRx3 <- matrix(rep(FD, (NumC)), NumR)
  FRx <- G/FRx3
  FRx[is.infinite(FRx)] <- 0
  return(FRx)
} #creates cause decomposition weight matrices

LostYears2<-function(FLT, B){
  # FLT <- LT1
  # B <- WW
  N <- dim(FLT)[1]
  AgeI <- rep(1, N)
  lx <- as.numeric(FLT$lx)/100000
  dx <- c(lx[-N]-lx[-1], lx[N])
  ax <- as.numeric(FLT$ax)
  Lx <- lx[-1]+ax[-N]*dx[-N]
  
  if(N==95){ 
    Lx[N] <- lx[N]*ax[N]
  }
  Rxi <- RxiMatrix(B,0)
  fxi <- RxiMatrix(B,1)
  Nrow <- dim(Rxi)[1]
  Ncol <- dim(Rxi)[2]
  ex <- sum(Lx[-(N)])/lx[1]
  LYL <- AgeI[-(N)]-Lx[-(N)]
  
  Nrow <- Nrow-1
  LYLi2 <- c()
  LYLi3 <- matrix(0,Nrow,Ncol)
  for (y in 1:(Nrow-1)){
    L <- matrix(0,Nrow,Ncol)
    L[y,] <- (AgeI[(y+1)]-ax[y])*dx[y]*Rxi[y,]
    L[(y+1):Nrow,]<-
      t(matrix(rep(AgeI[(y+1):Nrow],each=Ncol),Ncol)*
          matrix(rep(dx[y]*Rxi[y,],length((y+1):Nrow)),Ncol))
    LYLi2 <- rbind(LYLi2,colSums(L))
    LYLi3 <- (LYLi3+L)
  }
  y <- Nrow
  LYLi2 <- rbind(LYLi2,ax[y]*dx[y]*Rxi[y,])
  LYLi3[y,] <- LYLi3[y,]+LYLi2[y,]
  return(LYLi2)
}


