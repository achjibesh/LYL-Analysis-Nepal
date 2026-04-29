suppressPackageStartupMessages({
  library(haven)
  library(data.table)
  library(tidyverse)
  library(ggplot2)
  library(kableExtra)
  library(ggrepel)
  library(sf)
  library(dplyr)
  library(readxl)
  library(ggspatial)
  
})

options(scipen = 1000)



# DEGURBA map -------------------------------------------------------------

  dgub.code <- read.csv("D:/khoj_nso/data/DEGURBA_codes.csv") %>% mutate(id = prov*1000000+dist*10000+gapa*100+ward)%>% data.table()
  
  prov.nep <- st_read("D:/khoj_nso/Map shp file Nepal/Province/province.shp") %>% dplyr::select(fid, geometry)
  

  # Step 3: Read the shapefile
  gnid_all  <- read.csv("../data/GNPop_id_with_migid.csv")
  setDT(gnid_all)
  
  data <- st_read("../data/shape file ward level/ward_DD.shp")
  setDT(data)
  
  data<-data[Remarks=="okk"&OBJECTID==0,`:=` (DCODE=34,GN_CODE=1,STATE_CODE=2)]
  
  
  data<-data[,SDDGN := STATE_CODE*10000+DCODE*100+GN_CODE
  ][gnid_all,on=.(SDDGN=id),`:=`(new_id_cbs2021=new_id_cbs2021,gapaname=gapaname_cbs2021 )
  ][DISTRICT=="ROLPA" & GN_CODE==4, new_id_cbs2021:=54807][,region:=new_id_cbs2021*100+NEW_WARD_N ] %>% as.data.table()
  
  corrdt<-copy(data)[GaPa_NaPa == "Nechasalyan" & NEW_WARD_N==6
                     ][,`:=` (GaPa_NaPa = "Solududhkunda", Type_GN = "Nagarpalika", GN_CODE = 7,
                              NEW_WARD_N = 11, DDGNWW = 110711, DDGN = 11007, 
                              new_id_cbs2021 = 10307, region = 1030711) ]
  
  data.final <- rbind(data[!(GaPa_NaPa=="Nechasalyan" & NEW_WARD_N==6) ], corrdt
                      )[dgub.code, on=.(region=id), reg:=i.urbrurname][order(region)]
  data.final[, reg := gsub("Peri Urban", "Peri-urban", reg)][, reg := fifelse(is.na(reg), "Designated areas", reg)]
  
  
  data.final<-st_as_sf(data.final)
  
  p <- ggplot(data.final) +
    geom_sf(aes(fill = reg), color = "grey30", size = 0.1) +
    geom_sf(data = prov.nep, fill = NA, color = "black", size = 1) +
    
    scale_fill_manual(
      values = c( "Rural" = "#8dd", "Peri-urban" = "#fdae61", "Urban" = "#d7191c", "Designated areas" = "#1a9641"))+
    labs(title = "Degree of Urbanization (DEGURBA) in Nepal", fill = NULL) +
    annotation_scale(location = "bl", width_hint = 0.5, pad_x = unit(0.5, "in"),
                     pad_y = unit(0.75, "cm"), style = "bar", text_cex = 0.8, height = unit(0.1, "cm")) +
    annotation_north_arrow(location = "tr", which_north = "true",
                           pad_x = unit(0.75, "cm"), pad_y = unit(0.5, "cm"), style = north_arrow_fancy_orienteering(),
                           height = unit(1, "cm"), width = unit(1, "cm")) +
    theme_void() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9))
  

ggsave( filename = "../Articles/Mortality differential/DEGURBA_Nepal.png",
  plot = p, width = 10, height = 7, dpi = 300, bg = "white")


# functions ---------------------------------------------------------------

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


# data loading ------------------------------------------------------------
  
  #exposure population
  indidt <- readRDS("../data/cen2021/SampleData2021/SampleData2021/Data/mort_diff_indi_dt.rda")

  #death record
  deceased <- read_dta("../data/cen2021/SampleData2021/SampleData2021/Data/PCMS2021_Deceased.dta") %>% 
  mutate(across(where(is.labelled), as_factor)) %>%
  mutate(across(where(is.factor), as.character), deceased_wt = as.numeric(deceased_wt)) %>% 
  filter(h15age != "Not Reported") %>% data.table()


deathdt <- copy(deceased)[h15age != "Not Reported"
][, wt := deceased_wt * 197989 / sum(deceased_wt)
][,age:=as.numeric(h15age) ][age>=100, age:=100 
][,by=.(h15sex, age, h15caud),.(deaths=sum(wt))
][,setnames(.SD, c("h15sex", "h15caud"), c("sex","cause"))][order(age)]


popdt <- copy(indidt)[, wt := individual_wt * 29164578 / sum(individual_wt)
][,age:=as.numeric(q05)][age>=100, age:=100][,by=.(q04,age),.(pop=sum(wt))
][,setnames(.SD, c("q04"), c("sex"))][order(age)]


death.pop<- rbind(copy(deathdt)[,by=.(sex,age),.(deaths=sum(deaths))
][copy(popdt)[,by=.(sex, age),.(pop=sum(pop))], on=.(sex,age), pop:=i.pop],
copy(deathdt)[,by=.(age),.(deaths=sum(deaths))
][copy(popdt)[,by=.(age),.(pop=sum(pop))], on=.(age), pop:=i.pop][,sex:="Both"])[,mx:= deaths/ (pop)][sex!="Both"]


#log-quadratic mortality rates
tmp <- read.csv("../Articles/Mortality differential/nepal dgub all mx.csv")  %>% data.table()


death.pop.sm <- tmp[dgub=="Nepal"][,.(dgub,sex,age, deaths, pop, mx_smooth)
][,setnames(.SD, "mx_smooth", "mx")][,dgub:=NULL]



# data preparation, pop, cause deaths
NP_Mx <- copy(death.pop.sm)[,Year:=2021][,.(Year,sex,age,mx)] %>%
  pivot_wider(names_from = sex,values_from = mx) %>% rename("Age"="age") %>% 
  mutate(Female = ifelse(is.na(Female), 0.0005,Female)) # assign for NA

causedt <-  copy(deathdt)[
  cause %in% c("Communicable disease","Pregnancy/delivery complications"), cause := "Communicable"
][cause == "Non-communicable disease", cause := "NCD"
][cause %in% c("Crime/murder", "Suicide",
               "Natural calamities","Road accident", 
               "Other accident"), cause := "Injuries"
][cause %in% c("Don't know","Others", "Not reported"), cause := "Others"
][, .(deaths = sum(deaths)), by = .(sex, age, cause)][order(sex,age,cause)]

NP_cause_count <- causedt[,Year:=2021][,setnames(.SD, c("deaths","age", "cause","sex"),  c("Count", "Age",  "Cause","Sex"))]



#by pod
deathdt_p <- copy(deceased)[h15age != "Not Reported"
][, wt := deceased_wt * 197989 / sum(deceased_wt)
][,age:=as.numeric(h15age)][age>=100, age:=100 
][,by=.(dgub, h15sex, age, h15caud),.(deaths=sum(wt))
][,setnames(.SD, c("h15sex", "h15caud"), c("sex",  "cause"))][order(age)]


popdt_p <- copy(indidt)[, wt := individual_wt * 29164578 / sum(individual_wt)
][,age:=as.numeric(q05)][age>=100, age:=100][,by=.(dgub,q04,age),.(pop=sum(wt))
][,setnames(.SD, c("q04"), c("sex"))][order(age)]


death.pop_p<- copy(deathdt_p)[,by=.(dgub,sex,age),.(deaths=sum(deaths))
][copy(popdt_p)[,by=.(dgub,sex, age),.(pop=sum(pop))], on=.(dgub,sex,age), pop:=i.pop][,mx:= deaths/ (pop)]


#log-quadratic mortality rates
tmp_p <- read.csv("../Articles/Mortality differential/nepal dgub all mx.csv") %>% data.table()
death.pop.sm_p <- tmp_p[dgub!="Nepal"][,.(dgub,sex,age, deaths, pop, mx_smooth)][,setnames(.SD, "mx_smooth", "mx")]



# data preparation, pop, cause deaths
NP_Mx_p <- copy(death.pop.sm_p
)[,Year:=2021][,.(dgub,Year,sex,age,mx)] %>%
  pivot_wider(names_from = sex,values_from = mx) %>%
  rename("Age"="age") %>% 
  mutate(Female = ifelse(is.na(Female), 0.0005,Female))

causedt_p <-  copy(deathdt_p)[
  cause %in% c("Communicable disease","Pregnancy/delivery complications"), cause := "Communicable"
][cause == "Non-communicable disease", cause := "NCD"
][cause %in% c("Crime/murder", "Suicide",
               "Natural calamities","Road accident", 
               "Other accident"), cause := "Injuries"
][cause %in% c("Don't know","Others", "Not reported"), cause := "Others"
][, .(deaths = sum(deaths)), by = .(dgub,sex, age, cause)][order(dgub,sex,age,cause)]



NP_cause_count_p <- causedt_p[,Year:=2021
][,setnames(.SD, c("deaths","age", "cause","sex"),  c("Count", "Age",  "Cause","Sex"))]

NP_cause_count_p <- merge(CJ(
  dgub = c("Peri-urban", "Rural", "Urban"),
  Sex = c("Female", "Male"), Age = 0:100, Cause = unique(causedt_p$cause)),
  NP_cause_count_p, by=c("dgub","Sex", "Age", "Cause"), all.x = T)[is.na(Count)|Count<=0, Count:=1][,Year:=2021]


# LYL 

AGEL <- 95
Year <- 2021
Causes <- c("Communicable", "Injuries", "NCD", "Others")

cause_count_all <- merge(
  CJ(Sex = c("Female", "Male"), Age = 0:100, Cause = Causes),
  NP_cause_count[, by = .(Sex, Age, Cause, Year), .(Count = sum(Count))],
  by = c("Sex", "Age", "Cause"), all.x = TRUE
)[is.na(Count), Count := 1][, Year := 2021][, dgub := "Nepal"]

LYL_list_nep        <- list()
final_table_list_nep <- list()
life_table_list_nep <- list()


for (pod in c("Nepal","Peri-urban", "Rural", "Urban")) {
  for (sex_label in c("Male", "Female")) {
    
    Mx1 <- NP_Mx %>% filter(Year == 2021) %>% pull(sex_label)
    LT1 <- LifeTableMx(Mx1, sex_label)
    
    cause_count1 <- cause_count_all[Year == 2021 & dgub == pod & Sex == sex_label][order(Sex, Cause, Age)]
    cause_count1b <- matrix( cause_count1$Count,
                             ncol = length(unique(cause_count1$Cause)),
                             nrow = length(unique(cause_count1$Age)) )
    
    LT <- LT1[(0:AGEL) + 1, ]
    WW <- cause_count1b[(0:AGEL) + 2, ]
    
    # Save life table
    life_table_list_nep[[paste0(pod, "_", sex_label)]] <- data.table(LT)[
      , `:=`(dgub = pod, sex = sex_label)]
    
    # Observed estimates
    LYL_obs           <- LostYears2(LT, WW)
    colnames(LYL_obs) <- Causes
    LYL_cause_obs     <- colSums(LYL_obs)
    LYL_total_obs     <- sum(LYL_cause_obs)
    
    # internal ex calculation
    N_lt            <- nrow(LT)                   
    lx_int          <- as.numeric(LT$lx) / 100000
    dx_int          <- c(lx_int[-N_lt] - lx_int[-1], lx_int[N_lt])
    ax_int          <- as.numeric(LT$ax)
    Lx_int          <- lx_int[-1] + ax_int[-N_lt] * dx_int[-N_lt]  # length N_lt - 1 = 95
    trunc_LE_obs    <- sum(Lx_int[-N_lt]) / lx_int[1]           # sum of first 94 Lx terms
    
    LYL_list_nep[[paste0(pod, "_", sex_label)]] <- data.table(LYL_obs, sex = sex_label, dgub = pod, age = 0:AGEL )
    
    # Bootstrap 
    set.seed(123)
    B  <- 1000
    dx <- LT$dx
    px <- LT$lx
    K  <- length(Causes)
    
    LYL_boot <- matrix(NA, nrow = K, ncol = B)
    
    for (b in 1:B) {
      
      deaths_boot  <- rpois(length(dx), lambda = dx)
      mx_boot      <- deaths_boot / px
      LT_boot      <- LifeTableMx(mx_boot, sex_label)
      
      WW_boot <- WW
      for (i in 1:nrow(WW)) {
        WW_boot[i, ] <- rpois(ncol(WW), lambda = WW[i, ])
      }
      
      tmp           <- LostYears2(LT_boot, WW_boot)
      LYL_boot[, b] <- colSums(tmp)
    }
    
    #
    boot_mean_cause        <- rowMeans(LYL_boot)
    LYL_boot_shifted       <- LYL_boot - boot_mean_cause + LYL_cause_obs
    LYL_total_boot_shifted <- colSums(LYL_boot_shifted)
    trunc_LE_boot_shifted  <- AGEL - LYL_total_boot_shifted
    
    # CI
    LYL_CI_shifted <- t(apply(LYL_boot_shifted, 1, quantile, probs = c(0.025, 0.975)))
    
    cause_table <- data.frame( Cause   = Causes, LYL = LYL_cause_obs,
                               CI_low  = LYL_CI_shifted[, 1], CI_high = LYL_CI_shifted[, 2] )
    
    total_row <- data.frame( Cause = "Total", LYL = LYL_total_obs,
                             CI_low  = quantile(LYL_total_boot_shifted, 0.025), CI_high = quantile(LYL_total_boot_shifted, 0.975) )
    
    trunc_LE_row <- data.frame( Cause   = "LE",
                                LYL     = trunc_LE_obs, CI_low  = quantile(trunc_LE_boot_shifted, 0.025),
                                CI_high = quantile(trunc_LE_boot_shifted, 0.975))
    
    final_table_list_nep[[paste0(pod, "_", sex_label)]] <- data.table(
      rbind(cause_table, total_row, trunc_LE_row)
    )[, `:=`(dgub = pod, sex = sex_label)]
  }
}
final_nep <- rbindlist(final_table_list_nep)


