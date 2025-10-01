#Analyses
library(lavaan)
library(dagitty)

dag_PA1<- dagitty('dag {
                        bb="0,0,1,1"
                        ALKOHOLKONSUM_DRINKS_3 [adjusted,pos="0.373,0.540"]
                        hippocampi [outcome,pos="0.358,0.357"]
                        smoker [adjusted,pos="0.160,0.535"]
                        ADULT_PROB_AGE [adjusted,pos="0.258,0.170"]
                        TSA_PP_METs_mean_all [exposure,pos="0.162,0.355"]
                        SES2_SES3 [adjusted,pos="0.262,0.608"]
                        ALKOHOLKONSUM_DRINKS_3 -> hippocampi
                        ALKOHOLKONSUM_DRINKS_3 -> TSA_PP_METs_mean_all
                        ALKOHOLKONSUM_DRINKS_3 <-> smoker
                        smoker -> hippocampi
                        smoker -> TSA_PP_METs_mean_all
                        ADULT_PROB_AGE -> hippocampi
                        ADULT_PROB_AGE -> TSA_PP_METs_mean_all
                        TSA_PP_METs_mean_all -> hippocampi
                        SES2_SES3 -> ALKOHOLKONSUM_DRINKS_3
                        SES2_SES3 -> hippocampi
                        SES2_SES3 -> smoker
                        SES2_SES3 -> TSA_PP_METs_mean_all
                        }')

localTests( dag_PA1, test_sel_dag, type="cis.loess",
            R=500, max.conditioning.variables=5 )
adjustmentSets(dag_small, type="minimal")

#Lavaan regression analyses
#hippocampi unadjusted
unadj_IPAQ <-   "hippocampi ~ IPAQ_AKT_TOTAL_METHDAY"
unadj_IPAQsem <- sem(unadj_IPAQ, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_IPAQsem, standardized = TRUE)
standardizedsolution(unadj_IPAQsem, level=.95)

#hippocampi adjusted
adj_IPAQ <- "hippocampi ~ IPAQ_AKT_TOTAL_METHDAY + age_lin + age_2 + SES2 + SES3 + smoker + alcohol"
adj_IPAQsem <- sem(adj_IPAQ, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem, standardized = TRUE)
standardizedsolution(adj_IPAQsem, level=.95)

#BrainAGE unadjusted
unadj_BA <- "BA ~IPAQ_AKT_TOTAL_METHDAY"
unadj_IPAQsem_BA <- sem(unadj_BA, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_IPAQsem_BA, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_BA, level=.95)

#BrainAGE adjusted
adj_BA <- "BA ~ IPAQ_AKT_TOTAL_METHDAY + SES2 + SES3 + smoker + alcohol"
adj_IPAQsem_BA <- sem(adj_BA, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_BA, standardized = TRUE)
standardizedsolution(adj_IPAQsem_BA, level=.95)

#cognition TMT-A unadjusted
unadj_IPAQ_cog <-   "TMT_TIMEA ~ IPAQ_AKT_TOTAL_METHDAY"
unadj_IPAQsem_cog <- sem(unadj_IPAQ_cog, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cog, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cog, level=.95)

#cognition TMT-A adjusted
adj_IPAQ_cog <- "TMT_TIMEA ~ IPAQ_AKT_TOTAL_METHDAY + age_lin + SES2 + SES3 + smoker + alcohol"
adj_IPAQsem_cog <- sem(adj_IPAQ_cog, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cog, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cog, level=.95)

#cognition TMT-B unadjusted
unadj_IPAQ_cogB <-   "TMT_TIMEB ~ IPAQ_AKT_TOTAL_METHDAY"
unadj_IPAQsem_cogB <- sem(unadj_IPAQ_cogB, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cogB, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cogB, level=.95)

#cognition TMT-B adjusted
adj_IPAQ_cogB <- "TMT_TIMEB ~ IPAQ_AKT_TOTAL_METHDAY + age_lin + SES2 + SES3 + smoker + alcohol"
adj_IPAQsem_cogB <- sem(adj_IPAQ_cogB, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cogB, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cogB, level=.95)

#lazy: replace TOTAL with MVPA for moderate to vigorous PA (i.e., IPAQ_AKT_MVPAL_METHDAY)

#Sensitivity analyses
IPAQ_madults <- IPAQ_wf1%>%dplyr::filter(ADULT_PROB_AGE<60 & ADULT_PROB_AGE>=30)
IPAQ_old <- IPAQ_wf1%>%dplyr::filter(ADULT_PROB_AGE > 60)
IPAQ_men <-  IPAQ_wf1%>%dplyr::filter(ADULT_PROB_GENDER == 1)
IPAQ_women <-  IPAQ_wf1%>%dplyr::filter(ADULT_PROB_GENDER == 2)

#older hippocampi unadjusted
unadj_IPAQsem_old <- sem(unadj_IPAQ, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_IPAQsem_old, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_old, level=.95)

# older hippocampi adjusted
adj_IPAQsem_old <- sem(adj_IPAQ, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_old, standardized = TRUE)
standardizedsolution(adj_IPAQsem_old, level=.95)

#older: cognition
unadj_IPAQsem_cog_old <- sem(unadj_IPAQ_cog, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cog_old, fit.measures = T, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cog_old, level=.95)

adj_IPAQsem_cog_old <- sem(adj_IPAQ_cog, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cog_old, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cog_old, level=.95)

unadj_IPAQsem_cogB_old <- sem(unadj_IPAQ_cogB, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cogB_old, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cogB_old, level=.95)

adj_IPAQsem_cogB_old <- sem(adj_IPAQ_cogB, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cogB_old, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cogB_old, level=.95)

#older:BrainAGE
unadj_BAsem_old <- sem(unadj_BA, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_BAsem_old, standardized = TRUE)
standardizedsolution(unadj_BAsem_old, level=.95)

adj_BAsem_old <- sem(adj_BA, data = IPAQ_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_BAsem_old, standardized = TRUE)
standardizedsolution(adj_BAsem_old, level=.95)


#adults hippocampi adjusted
adj_IPAQsem_madult <- sem(adj_IPAQ, data = IPAQ_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_madult, standardized = TRUE)
standardizedsolution(adj_IPAQsem_madult, level=.95)

#adults: cognition
unadj_IPAQsem_cog_madult <- sem(unadj_IPAQ_cog, data = IPAQ_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cog_madult, fit.measures = T, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cog_madult, level=.95)

adj_IPAQsem_cog_madult <- sem(adj_IPAQ_cog, data = IPAQ_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cog_madult, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cog_madult, level=.95)

unadj_IPAQsem_cogB_madult <- sem(unadj_IPAQ_cogB, data = IPAQ_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cogB_madult, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cogB_madult, level=.95)

adj_IPAQsem_cogB_madult <- sem(adj_IPAQ_cogB, data = IPAQ_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cogB_madult, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cogB_madult, level=.95)

#adults:BrainAGE
unadj_BAsem_madult <- sem(unadj_BA, data = IPAQ_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_BAsem_madult, standardized = TRUE)
standardizedsolution(unadj_BAsem_madult, level=.95)

adj_BAsem_madult <- sem(adj_BA, data = IPAQ_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_BAsem_madult, standardized = TRUE)
standardizedsolution(adj_BAsem_madult, level=.95)


#gender stratification - lazy: replace men with women (data = IPAQ_women)
#hippocampi 
unadj_IPAQsem_men<- sem(unadj_IPAQ, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_IPAQsem_men, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_men, level=.95)

adj_IPAQsem_men <- sem(adj_IPAQ, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_men, standardized = TRUE)
standardizedsolution(adj_IPAQsem_men, level=.95)

#cognition
unadj_IPAQsem_cog_men <- sem(unadj_IPAQ_cog, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cog_men, fit.measures = T, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cog_men, level=.95)

adj_IPAQsem_cog_men <- sem(adj_IPAQ_cog, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cog_men, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cog_men, level=.95)

unadj_IPAQsem_cogB_men <- sem(unadj_IPAQ_cogB, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_cogB_men, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_cogB_men, level=.95)

adj_IPAQsem_cogB_men <- sem(adj_IPAQ_cogB, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_IPAQsem_cogB_men, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_IPAQsem_cogB_men, level=.95)

#BrainAGE
unadj_BAsem_men <- sem(unadj_BA, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_BAsem_men, standardized = TRUE)
standardizedsolution(unadj_BAsem_men, level=.95)

adj_BAsem_men <- sem(adj_BA, data = IPAQ_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_BAsem_men, standardized = TRUE)
standardizedsolution(adj_BAsem_men, level=.95)


#left hippocampus
unadj_IPAQ_Lhipo<-   "Lhipo ~ IPAQ_AKT_TOTAL_METHDAY"
unadj_IPAQsem_Lhipo <- sem(unadj_IPAQ_Lhipo, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(unadj_IPAQsem_Lhipo, standardized = TRUE)
standardizedsolution(unadj_IPAQsem_Lhipo, level=.95)

adj_IPAQ_Lhipo <- "Lhipo ~ IPAQ_AKT_TOTAL_METHDAY + age_lin + age_2 + SES2 + SES3 + smoker + alcohol"
adj_IPAQsem_Lhipo <- sem(adj_IPAQ_Lhipo, data = IPAQ_wf1, se = "robust", estimator = "MLR", missing = "fiml", fixed.x=F)
summary(adj_IPAQsem_Lhipo, standardized = TRUE)
standardizedsolution(adj_IPAQsem_Lhipo, level=.95)

######### Actigraphy analyses #############

#hippocampi
unadj_SW <-   "hippocampi ~ TSA_PP_METs_mean_all"
unadj_SWsem <- sem(unadj_SW, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem, standardized = TRUE, rsquare=T)
standardizedsolution(unadj_SWsem, level=.95)

adj_SW <- "hippocampi ~ TSA_PP_METs_mean_all + age_lin + age_2 + SES2 + SES3 + smoker + alcohol"
adj_SWsem <- sem(adj_SW, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem, standardized = TRUE)
standardizedsolution(adj_SWsem, level=.95)


#BrainAGE
unadj_SW_BA <-   "BA ~ TSA_PP_METs_mean_all"
unadj_SWsem_BA <- sem(unadj_SW_BA, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_BA, standardized = TRUE)
standardizedsolution(unadj_SWsem_BA, level=.95)

adj_SW_BA <- "BA ~ TSA_PP_METs_mean_all + SES2 + SES3 + smoker + alcohol"
adj_SWsem_BA <- sem(adj_SW_BA, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_BA, standardized = TRUE)
standardizedsolution(adj_SWsem_BA, level=.95)


#cognition
unadj_cogSW <-   "TMT_TIMEA ~ TSA_PP_METs_mean_all"
unadj_cogSWsem <- sem(unadj_cogSW, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWsem, fit.measures = T, standardized = TRUE)
standardizedsolution(unadj_cogSWsem, level=.95)

adj_cogSW <- "TMT_TIMEA ~ TSA_PP_METs_mean_all + age_lin + SES2 + SES3 + smoker + ALKOHOLKONSUM_DRINKS_3"
adj_cogSWsem <- sem(adj_cogSW, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_cogSWsem, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_cogSWsem, level=.95)

unadj_cogSWB <-   "TMT_TIMEB ~ TSA_PP_METs_mean_all"
unadj_cogSWsemB <- sem(unadj_cogSWB, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWsemB, fit.measures = T, standardized = TRUE)
standardizedsolution(unadj_cogSWsemB, level=.95)

adj_cogSWB <- "TMT_TIMEB ~ TSA_PP_METs_mean_all + age_lin + SES2 + SES3 + smoker + ALKOHOLKONSUM_DRINKS_3"
adj_cogSWsemB <- sem(adj_cogSWB, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_cogSWsemB, fit.measures = T, standardized = TRUE)
standardizedsolution(adj_cogSWsemB, level=.95)



#Sensitivity analyses
actigraphy_madults <- actigraphy_wf%>%dplyr::filter(ADULT_PROB_AGE<60 & ADULT_PROB_AGE>=30)
actigraphy_old <- actigraphy_wf%>%dplyr::filter(ADULT_PROB_AGE >= 60)
actigraphy_men <- actigraphy_wf%>%dplyr::filter(ADULT_PROB_GENDER==1)
actigraphy_women <- actigraphy_wf%>%dplyr::filter(ADULT_PROB_GENDER==2)


#older: hippocampi
unadj_SWsem_old <- sem(unadj_SW, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_old, standardized = TRUE)
standardizedsolution(unadj_SWsem_old, level=.95)

adj_SWsem_old <- sem(adj_SW, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_old, standardized = TRUE)
standardizedsolution(adj_SWsem_old, level=.95)

unadj_SWsem_old_Lhipo <- sem(unadj_SW_Lhipo, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_old_Lhipo, standardized = TRUE)
standardizedsolution(unadj_SWsem_old_Lhipo, level=.95)

adj_SWsem_old_Lhipo <- sem(adj_SW_Lhipo, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_old_Lhipo, standardized = TRUE)
standardizedsolution(adj_SWsem_old_Lhipo, level=.95)

#older: cognition
unadj_cogSWsem_old <- sem(unadj_cogSW, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWsem_old, standardized = TRUE)
standardizedsolution(unadj_cogSWsem_old, level=.95)

adj_cogSWsem_old <- sem(adj_cogSW, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = T)
summary(adj_cogSWsem_old, standardized = TRUE)
standardizedsolution(adj_cogSWsem_old, level=.95)

unadj_cogSWB_old <- sem(unadj_cogSWB, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWB_old, standardized = TRUE)
standardizedsolution(unadj_cogSWB_old, level=.95)

adj_cogSWB_old <- sem(adj_cogSWB, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = T)
summary(adj_cogSWB_old, standardized = TRUE)
standardizedsolution(adj_cogSWB_old, level=.95)

#older:BrainAGE
unadj_SWsem_BA_old <- sem(unadj_SW_BA, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_BA_old, standardized = TRUE)
standardizedsolution(unadj_SWsem_BA_old, level=.95)

adj_SWsem_BA_old <- sem(adj_SW_BA, data = actigraphy_old, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_BA_old, standardized = TRUE)
standardizedsolution(adj_SWsem_BA_old, level=.95)

#adults: hippocampi
unadj_SWsem_madults <- sem(unadj_SW, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_madults, standardized = TRUE)
standardizedsolution(unadj_SWsem_madults, level=.95)

adj_SWsem_madults <- sem(adj_SW, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_madults, standardized = TRUE)
standardizedsolution(adj_SWsem_madults, level=.95)

unadj_SWsem_madults_Lhipo <- sem(unadj_SW_Lhipo, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_madults_Lhipo, standardized = TRUE)
standardizedsolution(unadj_SWsem_madults_Lhipo, level=.95)

adj_SWsem_madults_Lhipo <- sem(adj_SW_Lhipo, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_madults_Lhipo, standardized = TRUE)
standardizedsolution(adj_SWsem_madults_Lhipo, level=.95)

#adults: cognition
unadj_cogSWsem_madults <- sem(unadj_cogSW, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWsem_madults, standardized = TRUE)
standardizedsolution(unadj_cogSWsem_madults, level=.95)

adj_cogSWsem_madults <- sem(adj_cogSW, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = T)
summary(adj_cogSWsem_madults, standardized = TRUE)
standardizedsolution(adj_cogSWsem_madults, level=.95)

unadj_cogSWB_madults <- sem(unadj_cogSWB, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWB_madults, standardized = TRUE)
standardizedsolution(unadj_cogSWB_madults, level=.95)

adj_cogSWB_madults <- sem(adj_cogSWB, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = T)
summary(adj_cogSWB_madults, standardized = TRUE)
standardizedsolution(adj_cogSWB_madults, level=.95)

#adults: BrainAGE
unadj_SWsem_BA_madults <- sem(unadj_SW_BA, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_BA_madults, standardized = TRUE)
standardizedsolution(unadj_SWsem_BA_madults, level=.95)

adj_SWsem_BA_madults <- sem(adj_SW_BA, data = actigraphy_madults, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_BA_madults, standardized = TRUE)
standardizedsolution(adj_SWsem_BA_madults, level=.95)

#gender stratification - again lazy replace men --> women

# hippocampi
unadj_SWsem_men <- sem(unadj_SW, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_men, standardized = TRUE)
standardizedsolution(unadj_SWsem_men, level=.95)

adj_SWsem_men <- sem(adj_SW, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_men, standardized = TRUE)
standardizedsolution(adj_SWsem_men, level=.95)

unadj_SWsem_men_Lhipo <- sem(unadj_SW_Lhipo, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_men_Lhipo, standardized = TRUE)
standardizedsolution(unadj_SWsem_men_Lhipo, level=.95)

adj_SWsem_men_Lhipo <- sem(adj_SW_Lhipo, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_men_Lhipo, standardized = TRUE)
standardizedsolution(adj_SWsem_men_Lhipo, level=.95)

#cognition
unadj_cogSWsem_men <- sem(unadj_cogSW, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWsem_men, standardized = TRUE)
standardizedsolution(unadj_cogSWsem_men, level=.95)

adj_cogSWsem_men <- sem(adj_cogSW, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = T)
summary(adj_cogSWsem_men, standardized = TRUE)
standardizedsolution(adj_cogSWsem_men, level=.95)

unadj_cogSWB_men <- sem(unadj_cogSWB, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_cogSWB_men, standardized = TRUE)
standardizedsolution(unadj_cogSWB_men, level=.95)

adj_cogSWB_men <- sem(adj_cogSWB, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = T)
summary(adj_cogSWB_men, standardized = TRUE)
standardizedsolution(adj_cogSWB_men, level=.95)

#BrainAGE
unadj_SWsem_BA_men <- sem(unadj_SW_BA, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_BA_men, standardized = TRUE)
standardizedsolution(unadj_SWsem_BA_men, level=.95)

adj_SWsem_BA_men <- sem(adj_SW_BA, data = actigraphy_men, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_BA_men, standardized = TRUE)
standardizedsolution(adj_SWsem_BA_men, level=.95)

#Left hippocampus
unadj_SW_Lhipo <-   "Lhipo ~ TSA_PP_METs_mean_all"
unadj_SWsem_Lhipo <- sem(unadj_SW_Lhipo, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(unadj_SWsem_Lhipo, standardized = TRUE)
standardizedsolution(unadj_SWsem_Lhipo, level=.95)

adj_SW_Lhipo <- "Lhipo ~ TSA_PP_METs_mean_all + age_lin + age_2 + SES2 + SES3 + smoker + alcohol"
adj_SWsem_Lhipo <- sem(adj_SW_Lhipo, data = actigraphy_wf, se = "robust", estimator = "MLR", missing = "fiml", fixed.x = F)
summary(adj_SWsem_Lhipo, standardized = TRUE)
standardizedsolution(adj_SWsem_Lhipo, level=.95)


#adjusting p-vals for multiple comparisons
pvals_whole <- c(0.0000001, 0.055,0.001, 0.0000001, 0.120, 0.105, 0.437, 0.021) 
p.adjust(pvals_whole, method = "fdr")

pvals_actigraphy <- c(0.053, 0.295, 0.582, 0.242) 
p.adjust(pvals_actigraphy, method = "fdr")

pvals_mvpa <- c(0.001, 0.044, 0.02, 0.00000001,0.245, 0.080, 0.598, 0.045) 
p.adjust(pvals_mvpa, method = "fdr")

pvals_lhipo <- c(0.0000001, 0.004,0.071, 0.179, 0.407, 0.487) 
p.adjust(pvals_lhipo, method = "fdr")

pvals_madults <- c(0.115, 0.703,0.643, 0.021, 0.112, 0.754, 0.282, 0.142) 
p.adjust(pvals_madults, method = "fdr")

pvals_actigraphy_madults <- c(0.576, 0.001, 0.808, 0.001) 
p.adjust(pvals_actigraphy_madults, method = "fdr")

pvals_actigraphy_old <- c(0.638, 0.954, 0.523, 0.942) 
p.adjust(pvals_actigraphy_old, method = "fdr")

pvals_mvpa_madults <- c(0.396, 0.968, 0.503, 0.108, 0.429,0.996, 0.386, 0.219) 
p.adjust(pvals_mvpa_madults, method = "fdr")

pvals_men_total <- c(0.001, 0.057, 0.072, 0.0000001, 0.049, 0.065, 0.914, 0.059)
p.adjust(pvals_men_total, method = "fdr")

pvals_women_total <- c(0.061, 0.395, 0.007, 0.003, 0.865, 0.572, 0.453, 0.442)
p.adjust(pvals_women_total, method = "fdr")

pvals_men_acti <- c(0.134, 0.667, 0.368, 0.760)
p.adjust(pvals_men_acti, method = "fdr")

pvals_women_acti <- c(0.083, 0.078, 0.462, 0.086)
p.adjust(pvals_women_acti, method = "fdr")

pvals_mvpa_men <- c(0.015, 0.035, 0.297, 0.007, 0.166, 0.044, 0.841, 0.198) 
p.adjust(pvals_mvpa_men, method = "fdr")

pvals_mvpa_women <- c(0.111, 0.216, 0.056, 0.017, 0.857, 0.559, 0.565, 0.397) 
p.adjust(pvals_mvpa_women, method = "fdr")