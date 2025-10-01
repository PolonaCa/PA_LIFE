#Follow-up

#follow up dataset curation
life_join_fu <- read_xlsx("~/Life-ADULT/pv801/data/data_follow-up/PV0801_datajoin.xlsx")
colnames(life_join_fu) <- paste0("fu_", colnames(life_join_fu))
colnames(life_join_fu)[1] <-  c("SIC")

neuromorph_gm_fu <- left_join(neuromorph_gm_fu, pseudonyms, by = "ID")
neuromorph_gm_fu <- neuromorph_gm_fu%>% dplyr::distinct(ID, .keep_all = TRUE)

colnames(neuromorph_gm_fu) <- paste0("fu_", colnames(neuromorph_gm_fu))
colnames(neuromorph_gm_fu)[132] <-  c("SIC")

#merge the datasets
life_join_fu <- left_join(life_join_fu, neuromorph_gm_fu, by = "SIC")

bl_fu <- life_main
bl_fu <- left_join(bl_fu, life_join_fu, by = "SIC")

actigraphy_fu <-  left_join(final, neuromorph_gm_fu, by = "SIC")

# calculate METs for the follow up from the VSAQ questionnaire
VSAQ <- read_xlsx('~/Life-ADULT/pv801/data/data_follow-up/PV0801_T01221_NODUP.xlsx')
life_demo <- read_xlsx('~/Life-ADULT/pv801/data/data_basis/PV0801_R00001.xlsx')

#derive the birth date of the participants. Take the middle of the month as a day of birth
life_demo$birth_date <- paste0(substr(life_demo$TEILNEHMER_GEB_JJJJMM, 1,4), "-", substr(life_demo$TEILNEHMER_GEB_JJJJMM,5,6), "-15")
life_demo$birth_date <- as.Date(life_demo$birth_date)
names(life_demo)[1] <- c("SIC")


#calculate the approximate age at the time of VSAQ questionnaire
VSAQ <- left_join(VSAQ, life_demo, by = "SIC")
VSAQ$VSAQ_EDAT <- as.Date(VSAQ$VSAQ_EDAT)
VSAQ <-  VSAQ %>% 
  dplyr::mutate(age = (VSAQ_EDAT - birth_date)/365)

VSAQ$age <- as.numeric(VSAQ$age)

#calculate the VSAQ score
VSAQ$erste <- as.numeric(str_sub(VSAQ$VSAQ_F8, 4, 5)) #I'm taking the first naming of activity when person feels uncomfortable
VSAQ <- VSAQ %>%
  dplyr::mutate(predicted_MET = 4.47 + (0.97 * erste) - (0.06 *age)) # the formula from Gawecki et al. (2019) 10.1136/bmjresp-2018-000351

#merge the VSAQ score with the main file
VSAQ_merge <-VSAQ %>% dplyr::select(SIC, predicted_MET)

bl_fu <- left_join(bl_fu, VSAQ_merge, by = "SIC")
rm(VSAQ_merge)

#get the follow-up BrainAGE
BA_fu <- BA_global %>%
  dplyr::filter(ses == "fu" & pat == T) %>%
  dplyr::select(-ses, - pat, -filename, -qualityratings_IQR, -basename)

colnames(BA_fu) <- c("BA_fu", "ID")

BA_fu$BA_fu <- as.numeric(BA_fu$BA_fu)

#add the actigraphy data
actigraphy4fu <- actigraphy_fu%>%dplyr::select(SIC, TSA_PP_METs_mean_all)

#prepare the relevant variables for the model
bl_fu <- left_join(bl_fu, BA_fu, by ="ID")
bl_fu <- left_join(bl_fu, actigraphy4fu, by="SIC")

#I exclude the same people from this dataset as from the bl ones
exclude_IPAQ <- IPAQ_wf$SIC[which(!IPAQ_wf$SIC%in% IPAQ_wf1$SIC)]
bl_fu_wf <- bl_fu_wf[!bl_fu_wf$SIC %in% exclude_IPAQ,] 
bl_fu_wf <- bl_fu_wf[!bl_fu_wf$ID %in% brain_lesions,]

bl_fu_wf <- bl_fu_wf%>%
  dplyr::select(ID, IPAQ_AKT_TOTAL_METMNWK, predicted_MET, 
                ADULT_PROB_AGE, ADULT_PROB_GENDER, TMT_TIMEA, fu_TMT_TIMEA,
                TMT_TIMEB, fu_TMT_TIMEB,BA, BA_fu, TSA_PP_METs_mean_all,
                fu_TMT_DATUM, TMT_DATUM, SES2_SES3, ADULT_PROB_GENDER)%>%
  dplyr::mutate(IPAQ_AKT_TOTAL_METHWK = (IPAQ_AKT_TOTAL_METMNWK/60)/7,,
                SES2 = ifelse(SES2_SES3 == 2, 1, 0),#recode into dummy vars
                SES3 = ifelse(SES2_SES3 == 3, 1, 0),
                ADULT_PROB_GENDER = ifelse(ADULT_PROB_GENDER==2, 0,1))

clean_cog <- bl_fu_wf1%>%dplyr::select(fu_TMT_TIMEB, TMT_TIMEB, IPAQ_AKT_TOTAL_METHWK, predicted_MET, ADULT_PROB_AGE)
clean_cog <- na.omit(clean_cog)

clean_ba <- bl_fu_wf1%>%dplyr::select(SIC, BA_fu, BA, IPAQ_AKT_TOTAL_METHWK, predicted_MET, ADULT_PROB_AGE)
clean_ba <- na.omit(clean_ba)


#quasi cross-lagged models
pa_model_BA <- '#quasi autoregressive paths
             BA_fu ~ BA
             predicted_MET ~ IPAQ_AKT_TOTAL_METHWK
          
            #quasi cross-lagged paths
            predicted_MET ~ BA
            BA_fu ~ IPAQ_AKT_TOTAL_METHWK
            
            #age as covariate
            IPAQ_AKT_TOTAL_METHWK ~ ADULT_PROB_AGE
            BA ~ ADULT_PROB_AGE
            predicted_MET ~ ADULT_PROB_AGE
            BA_fu ~ ADULT_PROB_AGE'

pa_model_cog <- '#quasi autoregressive paths
             fu_TMT_TIMEB ~ TMT_TIMEB
             predicted_MET ~ IPAQ_AKT_TOTAL_METHWK

            # quasi cross-lagged paths
            predicted_MET ~ TMT_TIMEB
            fu_TMT_TIMEB ~ IPAQ_AKT_TOTAL_METHWK
                      
            #age as covariate
            IPAQ_AKT_TOTAL_METHWK ~ ADULT_PROB_AGE
            TMT_TIMEB ~ ADULT_PROB_AGE
            predicted_MET ~ ADULT_PROB_AGE
            fu_TMT_TIMEB ~ ADULT_PROB_AGE'

sem_ba <- sem(pa_model_BA, data = clean_ba, se = "robust", estimator = "MLR")
summary(sem_ba, fit.measures = T, standardized = TRUE)

sem_cog <- sem(pa_model_cog , data = clean_cog, se = "robust", estimator = "MLR")
summary(sem_cog, fit.measures = T, standardized = TRUE)

#semPaths(sem_ba, 'std', layout = 'tree2', intercepts = FALSE)
#semPaths(sem_cog, 'std', layout = 'tree2', intercepts = FALSE)
