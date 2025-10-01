#Data preparation

library(haven)
library(readxl)
library(writexl)
library(stringr)
library(dplyr)

#load spss file with the actigraphy inclusion criteria
inclusion <- read_sav('~/Life-ADULT/pv801/actigraphy data/PV0801_T01408_MRT_15days_before.sav')
colnames(inclusion)[1] <- c("SIC")

#load full file with LIFE data
life_join <- read_excel('~/Life-ADULT/pv801/data/data_basis/PV0801_datajoin.xlsx')

#load pseudonyms to match to MRI data
pseudonyms <- read_xlsx('~/Life-ADULT/pv801/data/mrt_pseudonyme/pv801_mrt_pseudonyme.xlsx')
colnames(pseudonyms) <- c("SIC", "ID")

life_join <- left_join(life_join, pseudonyms, by = "SIC")

#exclude pilot participants if they have duplicated data
life_join$exclude <-  ifelse(duplicated(life_join$SIC) & (life_join$SGROUP == "A1_PILOT"), 1, 0)
life_main <-  life_join %>% 
  dplyr::filter(exclude == 0) %>%
  dplyr::select(-exclude) %>% 
  dplyr::distinct(ID, .keep_all = TRUE)



#load BrainAGE values 
# BrainAGE was calculated using BrainAGE tool, see: https://github.com/ChristianGaser/BrainAGE,
# with default settings, except linear trend correction, for which Cole's correction was used  
BA_global <- read.csv2('~/Life-ADULT/pv801/BA_LIFE/BA_cole_no_adni/BA_LIFE_roi0.csv', header = F, sep = "," )
colnames(BA_global) <- c("filename", "BA")
BA_global$ID <- str_sub(BA_global$filename, 8,17)
BA_global$ses <- str_sub(BA_global$filename, 23,24) #session: baseline
BA_global$pat <- str_detect(BA_global$filename, "ChPAT2")

BA_global$basename <- basename(BA_global$filename)
BA_global$basename <- str_remove(BA_global$basename, "rp1")
BA_global$basename <- str_remove(BA_global$basename, "_affine.nii@")

#load quality values to exclude low quality scans
#segmentation-based quality measures are saved during CAT12 preprocessing
quality <- read.csv2("~/Life-ADULT/CATxml.csv", header = T, sep = ",")
quality <- quality%>%dplyr::select(filename, qualityratings_IQR)
quality$qualityratings_IQR <- as.numeric(quality$qualityratings_IQR)

#get the name for matching the files
quality$basename <- basename(quality$filename)
quality$basename <- str_remove(quality$basename, "cat_")
quality$basename <- str_remove(quality$basename, ".xml")
quality <- quality[,-1]

BA_global <- left_join(BA_global, quality, by="basename")

#IDs to exclude (brain lesions)
brain_lesions <- c("#B#5#5#C4#2#8##5#A1#", "6#C#C#2#5#D#3#D#1#7", "D#4#5#6#2#6#D#C#B#D", "5#B#1#9#0#2#A#F5#0", "#C#B#6#6#19#7#F#E#B",
                   "0#7#6#3#0#F3#E#8#0#", "#4#9#C#8#4#7#0#6#7#6", "#E#2#7#1#7#1#1#C#6#5", "#F#6#E#E#6#A7#E#6#4#", "E#2#7#1#7#1#1#C#6#5",
                   "#6#D#C#8#F#A5##4E#2", "#2#0#5#7#9#1#0#C#5#7", "#D#5#A#0#D#8#8#9#4#B", "#2#0#B#6#9#85#2#E#C", "#B#4#93#D#C#9#C#9#9",
                   "#3#7#D#6#F#C#F#D#9#8", "#0#8#9#0#F#A#E#8#5#3", "#6#0#62#5#F#A#8#8#3#", "#1#8#1#7#F#D#B#5#F#8", "#0#0#A#4A#F#A#7#6#7", 
                   "#8#9#7#5#7#6#4#2#7#3", "4#D#8#9#8#E#7#8#9#0#", "#24#3#E#7#8#6#6##46", "1#7#2#E#9#99#4#E#B", "#B#9#D#91#2#D#7#D#C",
                   "A#5#F#B#8#6#7#E#8#7", "#5#1#0#8#8#A#2#6#1#0", "#0#3#A#C#1#A#51#8#6#", "#A#E#F#D#A#1#D#6#E#4", "5#6#C#D#F#2#5#7C#B")

#remove the scans with low quality and brain lesions
#based on visual inspection, I set the cut off for low quality at 2.4
BA_global <- BA_global%>%dplyr::filter(qualityratings_IQR<2.4)
BA_global <- BA_global[!BA_global$ID %in% brain_lesions,]

#match the data
BA_bl <- BA_global %>%
  dplyr::filter(ses == "bl" & pat == T) %>%
  dplyr::select(-ses, - pat, -filename)

BA_bl$BA <- as.numeric(BA_bl$BA)


life_main <- left_join(life_main, BA_bl, by = "ID")

#get ROI values
neuromorph_atlas <- read.csv2('~/spm12/toolbox/cat12/templates_MNI152NLin2009cAsym/neuromorphometrics.csv', header = T, sep = ";")
neuromorph <- read.csv2('~/Life-ADULT/pv801/LIFE_ROI_values/ROI_neuromorphometrics_Vgm.csv', header = T, sep = ",") 
global_TIV <- read.delim("~/Life-ADULT/pv801/LIFE_ROI_values/TIV.txt", header=FALSE)

#take only the regions with defined GM in Neuromorphometrics atlas
no_gm <- which(neuromorph_atlas$Vgm == 0)

neuromorph_gm <- neuromorph[, -(no_gm + 1)]

neuromorph_gm <- cbind(neuromorph_gm, global_TIV$V2)#append TIV info
colnames(neuromorph_gm)[ncol(neuromorph_gm)] <- c("TIV")


neuromorph_gm[,2:124] <- sapply(neuromorph_gm[,2:124], as.numeric)

#normalize the hippocampal volume as in Raz et al. 2005
TIV_rmodel <- lm(Right.Hippocampus ~ TIV, data=neuromorph_gm)
TIV_lmodel <- lm(Left.Hippocampus ~ TIV, data=neuromorph_gm)

neuromorph_gm$adj_Rhipo = neuromorph_gm$Right.Hippocampus - (as.numeric(TIV_rmodel$coefficients[2]))*(neuromorph_gm$TIV - mean(neuromorph_gm$TIV))

neuromorph_gm$adj_Lhipo = neuromorph_gm$Left.Hippocampus - (as.numeric(TIV_lmodel$coefficients[2]))*(neuromorph_gm$TIV - mean(neuromorph_gm$TIV))

rm(neuromorph_atlas, neuromorph, no_gm) 

#extract IDs and session info
fnames <- basename(neuromorph_gm$names)
subi <- unlist( str_locate_all(fnames[1],'sub-') )
neuromorph_gm$ID <- str_sub(fnames, subi[2]+1, subi[2]+10)
sesi <- unlist( str_locate_all(fnames[1],'ses-') )
neuromorph_gm$ses <- str_sub(fnames, sesi[2]+1, sesi[2]+2)
neuromorph_gm$basename <- basename(neuromorph_gm$names)

#add the quality rating and check the quality
neuromorph_gm <- left_join(neuromorph_gm, quality, by ="basename")

#remove the scans with low quality and brain lesions
#as above, I set the cut off for low quality at 2.4
neuromorph_gm <- neuromorph_gm%>%dplyr::filter(qualityratings_IQR<2.4)
neuromorph_gm <- neuromorph_gm[!neuromorph_gm$ID %in% brain_lesions,]


#retain baseline MRIs and remove the pilot data
neuromorph_gm$pat <- str_detect(neuromorph_gm$names, "ChPAT2")

neuromorph_gm_bl <- neuromorph_gm %>% dplyr::filter(pat == T & ses == "bl")
neuromorph_gm_bl <- distinct(neuromorph_gm_bl)

neuromorph_gm_fu <- neuromorph_gm %>% dplyr::filter(pat == T & ses == "fu")

#merge the MRI with main dataset
neuromorph_wf <- left_join(neuromorph_gm_bl, life_main, by = "ID") 

#merge with the actigraphy data
neuromorph_wf <- left_join(neuromorph_wf, inclusion, by = "SIC") 


rm(fnames, subi, sesi, neuromorph_numeric)


#Actigraphy data selection
neuromorph_wf$SW_max_date <- as.Date(neuromorph_wf$SW_max_date)#Sensewear date
neuromorph_wf$mrt_datum <- as.Date(neuromorph_wf$mrt_datum)

neuromorph_wf <-  neuromorph_wf %>% 
  dplyr::mutate(daydiff = mrt_datum - SW_max_date)

#take only people who had actigraphy data at most 14 days prior to MRI scanning
try <- neuromorph_wf %>% 
  dplyr::filter(daydiff <= 14 & daydiff >= 0) %>%
  dplyr::filter(!is.na(names))


#consider all actigraphy criteria to be met for the inclusion 
final <- try %>%
  dplyr::filter(Kriterium_PP_Tage == 1 & Kriterium_SW_Tage == 1 &
                  Kriterium_SW_else == 1 & Kriterium_V7 == 1 &
                  Kriterium_Plaus == 1)


actigraphy_wf <- final %>%
  dplyr::select(SIC, ADULT_PROB_AGE, ADULT_PROB_GENDER, 
                TSA_PP_METs_mean_all, TSA_PP_ST_mean_all,#actigraphy data
                IPAQ_AKT_TOTAL_METMNWK, #self-report PA data
                TMT_TIMEA, TMT_TIMEB, MMST_MMST,#cognitive-tests
                SES2_SES3, TOB2_SMOKING_STATUS_CURATED, TOB2_PACK_YEARS, 
                ALKOHOLKONSUM_DRINKS_3,#SES, lifestyle
                adj_Lhipo, adj_Rhipo, BA)


#data cleaning for actigraphy sample
actigraphy_wf <- final %>%
  dplyr::select(SIC, ADULT_PROB_AGE, ADULT_PROB_GENDER, 
                TSA_PP_METs_mean_all, TSA_PP_ST_mean_all,#actigraphy data
                IPAQ_AKT_TOTAL_METMNWK, IPAQ_AKT_INTENS_METMNWK, IPAQ_AKT_MODERAT_METMNWK, #self-report PA data
                TMT_TIMEA, TMT_TIMEB,  MMST_MMST,#cognitive tests
                SES2_SES3, TOB2_SMOKING_STATUS_CURATED, TOB2_PACK_YEARS, 
                ALKOHOLKONSUM_DRINKS_3,#SES, lifestyle
                adj_Lhipo, adj_Rhipo, BA)

actigraphy_wf$BA <- as.numeric(actigraphy_wf$BA)

#polynomial age
acti_age <- actigraphy_wf%>%
  dplyr::select(SIC, ADULT_PROB_AGE) %>% 
  na.omit()
poly_terms <- poly(acti_age$ADULT_PROB_AGE, 2)
acti_age$age_lin <- poly_terms[,1]
acti_age$age_2 <- poly_terms[,2]
acti_age <- acti_age[,-2]
names(acti_age) <- c("SIC", "age_lin", "age_2")

actigraphy_wf <- left_join(actigraphy_wf, acti_age, by="SIC")


#data cleaning
actigraphy_wf <- actigraphy_wf%>%
  dplyr::mutate(smoking = case_when(is.na(TOB2_PACK_YEARS)~0, TRUE~TOB2_PACK_YEARS),
                sex = case_when(ADULT_PROB_GENDER == 2 ~ 0, T ~ 1 ),
                hippocampi = ((adj_Lhipo + adj_Rhipo)/2), #average hippocampal GMV
                smoker = case_when(TOB2_SMOKING_STATUS_CURATED == 1 ~ 1,
                                   TOB2_SMOKING_STATUS_CURATED == 2 ~ 1, TRUE ~ 0),
                SES2 = ifelse(SES2_SES3 == 2, 1, 0),#recode into dummy vars
                SES3 = ifelse(SES2_SES3 == 3, 1, 0),
                Lhipo = adj_Lhipo,
                alcohol = ALKOHOLKONSUM_DRINKS_3/1000)



#IPAQ self-report data prepration
IPAQ_wf <- neuromorph_wf%>%dplyr::select(SIC, IPAQ_AKT_KAT, IPAQ_AKT_TOTAL_METMNWK, IPAQ_AKT_INTENS_METMNWK,IPAQ_AKT_MODERAT_METMNWK,
                                         adj_Lhipo, adj_Rhipo, BA,
                                         ADULT_PROB_AGE, SES2_SES3, ADULT_PROB_GENDER,
                                         TOB2_SMOKING_STATUS_CURATED, 
                                         ALKOHOLKONSUM_DRINKS_3,
                                         TMT_TIMEA, TMT_TIMEB,, MMST_MMST) #cognitive tests

#polynomial terms for age
IPAQ_age <- IPAQ_wf%>%
  dplyr::select(SIC, ADULT_PROB_AGE) %>% 
  na.omit()
poly_terms <- poly(IPAQ_age$ADULT_PROB_AGE, 2)
IPAQ_age$age_lin <- poly_terms[,1]
IPAQ_age$age_2 <- poly_terms[,2]
IPAQ_age <- IPAQ_age[,-2]
names(IPAQ_age) <- c("SIC", "age_lin", "age_2")

IPAQ_wf <- left_join(IPAQ_wf, IPAQ_age, by="SIC")



IPAQ_wf <- IPAQ_wf %>%
  dplyr::mutate(hippocampi = ((adj_Lhipo + adj_Rhipo)/2), #average hippocampal GMV
                SES2 = ifelse(SES2_SES3 == 2, 1, 0),#recode into dummy vars
                SES3 = ifelse(SES2_SES3 == 3, 1, 0),
                smoker = case_when(TOB2_SMOKING_STATUS_CURATED == 1 ~ 1,
                                   TOB2_SMOKING_STATUS_CURATED == 2 ~ 1, TRUE ~ 0),
                IPAQ_AKT_TOTAL_METHDAY = ((IPAQ_AKT_TOTAL_METMNWK/60)/7),
                IPAQ_AKT_INTENS_METHDAY = ((IPAQ_AKT_INTENS_METMNWK/60)/7),
                IPAQ_AKT_MODERAT_METHDAY = ((IPAQ_AKT_MODERAT_METMNWK/60)/7),
                IPAQ_AKT_MVPA_METHDAY = IPAQ_AKT_INTENS_METHDAY + IPAQ_AKT_MODERAT_METHDAY,
                alcohol = ALKOHOLKONSUM_DRINKS_3/1000,
                Lhipo = adj_Lhipo)

IPAQ_wf$BA <- as.numeric(IPAQ_wf$BA) 

#remove extreme IPAQ outliers
IPAQ_wf1 <- IPAQ_wf[-which(IPAQ_wf$IPAQ_AKT_TOTAL_METHDAY > 200),]

