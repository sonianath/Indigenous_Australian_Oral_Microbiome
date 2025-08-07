############ SOCIOBIOME INFLUENCES ORAL MICROBIOME AMONG INDIGENOUS AUSTRALIANS  #######################
#title: "CLEANING OF METADATA VARIABLES"
#author: "Sonia Nath"
#date 01/01/25

#Clear existing data and graphics
rm(list=ls())
graphics.off()
#Load Hmisc library
library(Hmisc)
library(dplyr)
#Read Data
setwd("~/DCP_data")
data2=read.csv('Adult_ID.csv') #has all the Participant
data1=read.csv('/Users/a1799090/DCP_data/DentalCareProjectAdu_DATA_2025-01-10_2212.csv')

data1 <- data1 %>% rename(p_ID = participant_id) #renaming the column name

# Bind the matched p_id2 to data

data1_ids <- data1$p_ID
data2_ids <- data2$p_ID

common_ids <- intersect(data1_ids, data2_ids)
merged_df <- data.frame(p_ID = common_ids)
merged_df <- merge(merged_df, data2, by = "p_ID")
merged_df <- merge(merged_df, data1, by = "p_ID")

# saving the result to a new CSV file
write.csv(merged_df, 'merged_data.csv', row.names = FALSE)

data=read.csv('merged_data.csv')
data<- merged_df
#Setting Labels
#Basic Details
label(data$p_ID)="Participant ID"
data$redcap_survey_identifier <- NULL
label(data$a_background_information_timestamp)="Survey Timestamp"
label(data$ind_indentity)="identify"
label(data$education)="Level of education"
label(data$income)="Income"
label(data$income_other)="Income other"
label(data$healthcare_card)="Health Care Card"
label(data$people_stayed)="People stayed night?"
label(data$car_own)="Own car?"

data$a_background_information_complete <- NULL

#Smoking
data$b_tobacco_and_alcohol_consumption_timestamp <- NULL
label(data$smoker)="Smoked >100 cig?"
label(data$smoking_history)="Currently smoke cigarettes"
label(data$smokecig_years)="Smoked years"
label(data$smokecig_months)="smoked months."
label(data$smoke_per_day)="Smoke current freq/day"
label(data$stopsmoke_years)="Stop smoke years"
#label(data$stopsmoke_months)='Stop smoke years'                                                                                                                                                                                                                                                                                                ."
label(data$pastsmoke_years)="Past smoke years"
label(data$pastsmoke_months)="Past smoke months"
label(data$stop_smoke_num)="Smoke current freq/day"
label(data$chew_tobacco)="Chew tobacco"
label(data$drink_alcohol)="Alcohol freq"
label(data$drinks_number)="Alcohol drink number"
label(data$non_tobacco)="Non-tobacco use"
label(data$prescip_drugs)="Non-prescription drug use?"

data$b_tobacco_and_alcohol_consumption_complete <- NULL
data$c_self_rated_health_timestamp <- NULL
label(data$gen_health_rating)="general health rate"
label(data$oral_health_rating)="oral health rate"
data$c_self_rated_health_complete <- NULL

data$d_dental_behaviours_timestamp <- NULL
label(data$last_dent_visit)="Last dental visit"
label(data$dentist_reason)="Reason for visiting dentist"
label(data$dentist_cost)="Not visit dentist cost"
label(data$pay_100_dollar)="$100 dental"
data$d_dental_behaviours_complete <- NULL
data$e_troubles_from_dental_problem_timestamp <- NULL

label(data$prounc)=" pronouncing"
label(data$taste)="taste"
label(data$pain)="painful aching mouth?"
label(data$uncomf)=" uncomfortable to eat?"
label(data$self_concious)="self-concious"
label(data$tense)="tense"
label(data$diet)="diet unsatisfactory"
label(data$meals_interupt)="interrupt meals"
label(data$relax_difficult)="difficult to relax"
label(data$embarrassed)="embarrassed"
label(data$irritable)="irritable"
data <- data %>%
  rename(job_difficult = job_difficult)
label(data$job_difficult)="usual jobs"

label(data$unble_functon)="unable to function"
data$e_troubles_from_dental_problem_complete <- NULL

data$f_general_quality_of_life_timestamp <- NULL
label(data$walking)="Mobility"
label(data$self_care)="Self-care"
label(data$activities)="Usual activities"
label(data$discomfort)="General pain/discomfort"
label(data$anxiety_depression)="Anxiety/Depression"
data$f_general_quality_of_life_complete <- NULL

data$g_mental_and_emotional_wellbeing_timestamp <- NULL
label(data$feeling_scared)="frightened, scared, or nervous"
label(data$feeling_hopeless)="hopeless,that nothing will get better"
label(data$feeling_restless)="sit still or rest"
label(data$feeling_depressed)="felt depressed or no good"
label(data$too_hard)="couldnt do anything,all too hard"
label(data$feeling_worthless)=" no good about yourself,rubbish or worthless"
label(data$feeling_in_control)="no hold or control"
label(data$fix_problems)="cant fix the problems"
label(data$can_change)="nothing you can do or say to change things"
label(data$nothing_better)="sad or no good"
label(data$no_one_listening)="no one is listening, telling what to do"
label(data$make_decisions)=" make your own decisions"
label(data$do_anything)="do anything"
label(data$weak_spirit)="spirit was weak?"
label(data$drinking_often)="drinking more grog (alcohol) or smoking more yarndi (marijuana)"
label(data$feeling_homesick)="homesick, lonely for family or home"
label(data$feeling_angry)="anger"
label(data$feeling_worried)="too much worry"
label(data$thinking_about_worry)="cant stop thinking things that cause you to worry"
label(data$feeling_cranky)="cranky, irritable"
data$g_mental_and_emotional_wellbeing_complete <-NULL

data$h_diet_and_exercise_timestamp <-NULL
label(data$fruit_serving)="1. Fruit and/or natural unsweetened fruit juice (serving = 1 medium piece or 2 small pieces, or 1 medium glass)"
label(data$juice_serving)="2. Sweetened fruit drinks/juices (serving = 1 medium glass)"
label(data$sweetened_drink)="3. Sweetened (non-diet) soft drinks, mineral waters, cordials, and sports drinks (serving = 1 medium glass)"
label(data$diet_drink)="4. DIET soft drinks, mineral waters, cordials, and sports drinks (serving = 1 medium glass)"
label(data$cake_serving)="5. Biscuits, cakes, puddings (serving = 2 biscuits, or 1 slice cake, or 1 cup cake)"
label(data$sugar_serving)="6. Table sugar (in drinks, on cereals, etc.) (serving = 1 teaspoon)"
label(data$confectionery_serving)="7. Chocolate and sugar-based lollies (serving = 1 chocolate bar, or 4-5 lollies)"
label(data$syrups_serving)="8. Syrups, jams, and sweet spreads (serving = 1 tablespoon)"
label(data$bars_serving)="Muesli bars and health bars (serving = 1 bar)"
label(data$vigorous_activity)="TOTAL FREQ vigorous physical last week"
label(data$time_vigorous)="TOTAL TIME vigorous physical last week"
label(data$moderate_activity)="TOTAL FREQ moderate physical last week"
label(data$time_moderate)="TOTAL TIME moderate physical last week"
data$h_diet_and_exercise_complete <- NULL

label(data$clinician)="Clinician"
label(data$assessor)="Assessor"
label(data$location)="Location"
label(data$buccal_mucosa)="Buccal mucosa R/L"
label(data$lingual_mucosa)="Lingual mucosa R/L"
label(data$lip_mucosa)="Lip mucosa R/L"
label(data$tongue)="Tongue R/L"
label(data$palate)="Palate R/L"
label(data$calculus_18)="calculus16"
label(data$calculus_11)="calculus11"
label(data$calculus_26)="calculus26"
label(data$calculus_36)="calculus36"
label(data$calculus_31)="calculus31"
label(data$calculus_46)="calculus46"
label(data$plaque_16)="plaque16"
label(data$plaque_11)="plaque11"
label(data$plaque_26)="plaque26"
label(data$plaque_36)="plaque36"
label(data$plaque_31)="plaque31"
label(data$plaque_46)="plaque46"
label(data$samples_collected___1)="Sample Plaque"
label(data$samples_collected___2)="Sample Calculus"
label(data$samples_collected___3)="Sample Saliva"
label(data$varnish_application)="Fluoride varnish application"
label(data$pd18_db)="PD 18 Disto buccal"
label(data$pd18_mid_b)="PD18 Mid buccal"
label(data$pd18_mes_b)="PD18 Mesio buccal"
label(data$pd18_dl)="PD18 Disto lingual"
label(data$pd18_mid_l)="PD18 Mid lingual"
label(data$pd18_mes_l)="PD18 Mesio lingual"
label(data$bop18)="18 BOP"
label(data$rc18_db)="REC18 Disto buccal"
label(data$rc18_mid_b)="REC18 Mid buccal"
label(data$rc18_mes_b)="REC18 Mesio buccal"
label(data$rc18_dl)="REC18 Disto lingual"
label(data$rc18_mid_l)="REC18 Mid lingual"
label(data$rc18_mes_l)="REC18 Mesio lingual"
label(data$ts18_o)="18Occlusal"
label(data$ts18_m)="18Mesial"
label(data$ts18_b)="18Buccal"
label(data$ts18_d)="18Distal"
label(data$ts18_l)="18Lingual"
label(data$ts18)="Tooth status 18"
label(data$others_18)="Other 18"
label(data$pd17_db)="PD17 Disto buccal"
label(data$pd17_mid_b)="PD17 Mid buccal"
label(data$pd17_mes_b)="PD17 Mesio buccal"
label(data$pd17_dl)="PD17 Disto lingual"
label(data$pd17_mid_l)="PD17 Mid lingual"
label(data$pd17_mes_l)="PD17 Mesio lingual"
label(data$bop17)="17 BOP"
label(data$rc17_db)="REC17 Disto buccal"
label(data$rc17_mid_b)="REC17 Mid buccal"
label(data$rc17_mes_b)="REC17 Mesio buccal"
label(data$rc17_dl)="REC17 Disto lingual"
label(data$rc17_mid_l)="REC17 Mid lingual"
label(data$rc17_mes_l)="REC17 Mesio lingual"
label(data$ts17_o)="17Occlusal"
label(data$ts17_m)="17Mesial"
label(data$ts17_b)="17Buccal"
label(data$ts17_d)="17Distal"
label(data$ts17_l)="17Lingual"
label(data$ts17)="Tooth status 17"
label(data$others_17)="Others 17"
label(data$pd16_db)="PD16 Disto buccal"
label(data$pd16_mid_b)="PD16 Mid buccal"
label(data$pd16_mes_b)="PD16 Mesio buccal"
label(data$pd16_dl)="PD16 Disto lingual"
label(data$pd16_mid_l)="PD16 Mid lingual"
label(data$pd16_mes_l)="PD16 Mesio lingual"
label(data$bop16)="16 BOP"
label(data$rc16_db)="REC16 Disto buccal"
label(data$rc16_mid_b)="REC16 Mid buccal"
label(data$rc16_mes_b)="REC16 Mesio buccal"
label(data$rc16_dl)="REC16 Disto lingual"
label(data$rc16_mes_l)="REC16 Mesio lingual"
label(data$rc16_mid_l)="REC16 Mid lingual"
label(data$ts16_o)="16Occlusal"
label(data$ts16_m)="16Mesial"
label(data$ts16_b)="16Buccal"
label(data$ts16_d)="16Distal"
label(data$ts16_l)="16Lingual"
label(data$ts16)="Tooth status 16"
label(data$others_16)="Others 16"
label(data$pd15_db)="PD15 Disto buccal"
label(data$pd15_mid_b)="PD15 Mid buccal"
label(data$pd15_mes_b)="PD15 Mesio buccal"
label(data$pd15_dl)="PD15 Disto lingual"
label(data$pd15_mid_l)="PD15 Mid lingual"
label(data$pd15_mes_l)="PD15 Mesio lingual"
label(data$bop15)="15 BOP"
label(data$rc15_db)="REC15 Disto buccal"
label(data$rc15_mid_b)="REC15 Mid buccal"
label(data$rc15_mes_b)="REC15 Mesio buccal"
label(data$rc15_dl)="REC15 Disto lingual"
label(data$rc15_mid_l)="REC15 Mid Lingual"
label(data$rc15_mes_l)="REC15 Mesio lingual"
label(data$ts15_o)="15Occlusal"
label(data$ts15_m)="15Mesial"
label(data$ts15_b)="15Buccal"
label(data$ts15_d)="15Distal"
label(data$ts15_l)="15Lingual"
label(data$ts15)="Tooth status 15"
label(data$others_15)="Others 15"
label(data$pd14_db)="PD14 Disto buccal"
label(data$pd14_mid_b)="PD14 Mid buccal"
label(data$pd14_mes_b)="PD14 Mesio buccal"
label(data$pd14_dl)="PD14 Disto lingual"
label(data$pd14_mid_l)="PD14 Mid lingual"
label(data$pd14_mes_l)="PD14 Mesio lingual"
label(data$bop14)="14 BOP"
label(data$rc14_db)="REC14 Disto buccal"
label(data$rc14_mid_b)="REC14 Mid buccal"
label(data$rc14_mes_b)="REC14 Mesio buccal"
label(data$rc14_dl)="REC14 Disto lingual"
label(data$rc14_mid_l)="REC14 Mid lingual"
label(data$rc14_mes_l)="REC14 Mesio lingual"
label(data$ts14_o)="14Occlusal"
label(data$ts14_m)="14Mesial"
label(data$ts14_b)="14Buccal"
label(data$ts14_d)="14Distal"
label(data$ts14_l)="14Lingual"
label(data$ts14)="Tooth status 14"
label(data$others_14)="Others 14"
label(data$pd13_db)="Disto buccal"
label(data$pd13_mid_b)="PD13 Mid buccal"
label(data$pd13_mes_b)="PD13 Mesio buccal"
label(data$pd13_dl)="PD13 Disto lingual"
label(data$pd13_mid_l)="PD13 Mid lingual"
label(data$pd13_mes_l)="PD13 Mesio lingual"
label(data$bop13)="13 BOP"
label(data$rc13_db)="REC13 Disto buccal"
label(data$rc13_mid_b)="REC13 Mid buccal"
label(data$rc13_mes_b)="REC13 Mesio buccal"
label(data$rc13_dl)="REC13 Disto lingual"
label(data$rc13_mid_l)="REC13 Mid lingual"
label(data$rc13_mes_l)="REC13 Mesio lingual"
label(data$ts13_o)="Occlusal"
label(data$ts13_m)="13 Mesial"
label(data$ts13_b)="13 Buccal "
label(data$ts13_d)="13 Distal"
label(data$ts13_l)="13 Lingual"
label(data$ts13)="Tooth status 13"
label(data$others_13)="Others 13"
label(data$pd12_db)="PD12 Disto buccal"
label(data$pd12_mid_b)="PD12 Mid buccal"
label(data$pd12_mes_b)="PD12Mesio buccal"
label(data$pd12_dl)="PD12Disto lingual"
label(data$pd12_mid_l)="PD12Mid lingual"
label(data$pd12_mes_l)="PD12Mesio lingual"
label(data$bop12)="12 BOP"
label(data$rc12_db)="REC12 Disto buccal"
label(data$rc12_mid_b)="REC12 Mid buccal"
label(data$rc12_mes_b)="REC12 Mesio buccal"
label(data$rc12_dl)="REC12D isto lingual"
label(data$rc12_mid_l)="REC12 Mid lingual"
label(data$rc12_mes_l)="REC12 Mesio lingual"
label(data$ts12_o)="12Occlusal "
label(data$ts12_m)="12Mesial"
label(data$ts12_b)="12Buccal"
label(data$ts12_d)="12Distal"
label(data$ts12_l)="12Lingual"
label(data$ts12)="Tooth status 12"
label(data$others_12)="Others 12"
label(data$pd11_db)="Disto buccal"
label(data$pd11_mid_b)="PD11 Mid buccal"
label(data$pd11_mes_b)="PD11 Mesio buccal"
label(data$pd11_dl)="PD11 Disto lingual"
label(data$pd11_mid_l)="PD11 Mid lingual"
label(data$pd11_mes_l)="PD11 Mesio lingual"
label(data$bop11)="11 BOP"
label(data$rc11_db)="REC11 Disto buccal"
label(data$rc11_mid_b)="REC11 Mid buccal"
label(data$rc11_mes_b)="REC11 Mesio buccal"
label(data$rc11_dl)="REC11 Disto lingual"
label(data$rc11_mid_l)="REC11 Mid lingual"
label(data$rc11_mes_l)="REC11 Mesio lingual"
label(data$ts11_o)="11Occlusal"
label(data$ts11_m)="11Mesial"
label(data$ts11_b)="11Buccal"
label(data$ts11_d)="11Distal"
label(data$ts11_l)="11Lingual"
label(data$ts11)="Tooth status 11"
label(data$others_11)="Others 11"
label(data$pd21_db)="PD21 Disto buccal"
label(data$pd21_mid_b)="PD21 Mid buccal"
label(data$pd21_mes_b)="PD21 Mesio buccal"
label(data$pd21_dl)="PD21 Disto lingual"
label(data$pd21_mid_l)="PD21 Mid lingual"
label(data$pd21_mes_l)="PD21 Mesio lingual"
label(data$bop21)="21 BOP"
label(data$rc21_db)="REC21 Disto buccal"
label(data$rc21_mid_b)="REC21 Mid buccal"
label(data$rc21_mes_b)="REC21 Mesio buccal"
label(data$rc21_dl)="REC21 Disto lingual"
label(data$rc21_mid_l)="REC21 Mid lingual"
label(data$rc21_mes_l)="REC21 Mesio lingual"
label(data$ts21_o)="21Occlusal "
label(data$ts21_m)="21Mesial"
label(data$ts21_b)="21Buccal"
label(data$ts21_d)="21Distal"
label(data$ts21_l)="21Lingual"
label(data$ts21)="Tooth status 21"
label(data$others_21)="Other 21"
label(data$pd22_db)="PD22 Disto buccal"
label(data$pd22_mid_b)="PD22 Mid buccal"
label(data$pd22_mes_b)="PD22 Mesio buccal"
label(data$pd22_dl)="PD22 Disto lingual"
label(data$pd22_mid_l)="PD22 Mid lingual"
label(data$pd22_mes_l)="PD22 Mesio lingual"
label(data$bop22)="22 BOP"
label(data$rc22_db)="REC22 Disto buccal"
label(data$rc22_mid_b)="REC22 Mid buccal"
label(data$rc22_mes_b)="REC22 Mesio buccal"
label(data$rc22_dl)="REC22 Disto lingual"
label(data$rc22_mid_l)="REC22 Mid lingual"
label(data$rc22_mes_l)="REC22 Mesio lingual"
label(data$ts22_o)="22Occlusal"
label(data$ts22_m)="22Mesial"
label(data$ts22_b)="22Buccal"
label(data$ts22_d)="22Distal"
label(data$ts22_l)="22Lingual"
label(data$ts22)="Tooth status 22"
label(data$others_22)="Others 22"
label(data$pd23_db)="PD23 Disto buccal"
label(data$pd23_mid_b)="PD23 Mid buccal"
label(data$pd23_mes_b)="PD23 Mesio buccal"
label(data$pd23_dl)="PD23 Disto lingual"
label(data$pd23_mid_l)="PD23 Mid lingual"
label(data$pd23_mes_l)="PD23 Mesio lingual"
label(data$bop23)="23 BOP"
label(data$rc23_db)="REC23 Disto buccal"
label(data$rc23_mid_b)="REC23 Mid buccal"
label(data$rc23_mes_b)="REC23Mesio buccal"
label(data$rc23_dl)="REC23Disto lingual"
label(data$rc23_mid_l)="REC23Mid lingual"
label(data$rc23_mes_l)="REC23Mesio lingual"
label(data$ts23_o)="23Occlusal"
label(data$ts23_m)="23Mesial"
label(data$ts23_b)="23Buccal"
label(data$ts23_d)="23Distal"
label(data$ts23_l)="23Lingual"
label(data$ts23)="Tooth status 23"
label(data$others_23)="Others 23"
label(data$pd24_db)="PD24 Disto buccal"
label(data$pd24_mid_b)="PD24 Mid buccal"
label(data$pd24_mes_b)="PD24 Mesio buccal"
label(data$pd24_dl)="PD24 Disto lingual"
label(data$pd24_mid_l)="PD24 Mid lingual"
label(data$pd24_mes_l)="PD24 Mesio lingual"
label(data$bop24)="24 BOP"
label(data$rc24_db)="REC24 Disto buccal"
label(data$rc24_mid_b)="REC24 Mid buccal"
label(data$rc24_mes_b)="REC24 Mesio buccal"
label(data$rc24_dl)="REC24 Disto lingual"
label(data$rc24_mid_l)="REC24 Mid Lingual"
label(data$rc24_mes_l)="REC24 Mesio lingual"
label(data$ts24_o)="24Occlusal"
label(data$ts24_m)="24Mesial"
label(data$ts24_b)="24Buccal"
label(data$ts24_d)="24Distal"
label(data$ts24_l)="24Lingual"
label(data$ts24)="Tooth status 24"
label(data$others_24)="Others 24"
label(data$pd25_db)="Disto buccal"
label(data$pd25_mid_b)="PD25 Mid buccal"
label(data$pd25_mes_b)="PD25 Mesio buccal"
label(data$pd25_dl)="PD25 Disto lingual"
label(data$pd25_mid_l)="PD25 Mid lingual"
label(data$pd25_mes_l)="PD25 Mesio lingual"
label(data$bop25)="25 BOP"
label(data$rc25_db)="REC25 Disto buccal"
label(data$rc25_mid_b)="REC25 Mid buccal"
label(data$rc25_mes_b)="REC25 Mesio buccal"
label(data$rc25_dl)="REC25 Disto lingual"
label(data$rc25_mid_l)="REC25Mid lingual"
label(data$rc25_mes_l)="REC25 Mesio lingual"
label(data$ts25_o)="25Occlusal"
label(data$ts25_m)="25Mesial"
label(data$ts25_b)="25Buccal"
label(data$ts25_d)="25Distal"
label(data$ts25_l)="25Lingual"
label(data$ts25)="Tooth status 25"
label(data$others_25)="Others 25"
label(data$pd26_db)="Disto buccal"
label(data$pd26_mid_b)="Mid buccal"
label(data$pd26_mes_b)="Mesio buccal"
label(data$pd26_dl)="Disto lingual"
label(data$pd26_mid_l)="Mid lingual"
label(data$pd26_mes_l)="Mesio lingual"
label(data$bop26)="26 BOP"
label(data$rc26_db)="Disto buccal"
label(data$rc26_mid_b)="Mid buccal"
label(data$rc26_mes_b)="Mesio buccal"
label(data$rc26_dl)="Disto lingual"
label(data$rc26_mid_l)="Mid lingual"
label(data$rc26_mes_l)="Mesio lingual"
label(data$ts26_o)="Occlusal"
label(data$ts26_m)="Mesial"
label(data$ts26_b)="Buccal"
label(data$ts26_d)="Distal"
label(data$ts26_l)="Lingual"
label(data$ts26)="Tooth status 26"
label(data$others_26)="Others 26"
label(data$pd27_db)="Disto buccal"
label(data$pd27_mid_b)="Mid buccal"
label(data$pd27_mes_b)="Mesio buccal"
label(data$pd27_dl)="Disto lingual"
label(data$pd27_mid_l)="Mid lingual"
label(data$pd27_mes_l)="Mesio lingual"
label(data$bop27)="27 BOP"
label(data$rc27_db)="Disto buccal"
label(data$rc27_mid_b)="Mid buccal"
label(data$rc27_mes_b)="Mesio buccal"
label(data$rc27_dl)="Disto lingual"
label(data$rc27_mid_l)="Mid lingual"
label(data$rc27_mes_l)="Mesio lingual"
label(data$ts27_o)="Occlusal"
label(data$ts27_m)="Mesial"
label(data$ts27_b)="Buccal"
label(data$ts27_d)="Distal"
label(data$ts27_l)="Lingual"
label(data$ts27)="Tooth status 27"
label(data$others_27)="Others 27"
label(data$pd28_db)="Disto buccal"
label(data$pd28_mid_b)="Mid buccal"
label(data$pd28_mes_b)="Mesio buccal"
label(data$pd28_dl)="Disto lingual"
label(data$pd28_mid_l)="Mid lingual"
label(data$pd28_mes_l)="Mesio lingual"
label(data$rc28_db)="Disto buccal"
label(data$rc28_mid_b)="Mid buccal"
label(data$rc28_mes_b)="Mesio buccal"
label(data$rc28_dl)="Disto lingual"
label(data$rc28_mid_l)="Mid lingual"
label(data$rc28_mes_l)="Mesio lingual"
label(data$bop28)="28 BOP"
label(data$ts28_o)="Occlusal"
label(data$ts28_m)="Mesial"
label(data$ts28_b)="Buccal"
label(data$ts28_d)="Distal"
label(data$ts28_l)="Lingual"
label(data$ts28)="Tooth status 28"
label(data$others_28)="Others 28"
label(data$pd38_db)="Disto buccal"
label(data$pd38_mid_b)="Mid buccal"
label(data$pd38_mes_b)="Mesio buccal"
label(data$pd38_dl)="Disto lingual"
label(data$pd38_mid_l)="Mid lingual"
label(data$pd38_mes_l)="Mesio lingual"
label(data$bop38)="38 BOP"
label(data$rc38_db)="Disto buccal"
label(data$rc38_mid_b)="Mid buccal"
label(data$rc38_mes_b)="Mesio buccal"
label(data$rc38_dl)="Disto lingual"
label(data$rc38_mid_l)="Mid lingual"
label(data$rc38_mes_l)="Mesio lingual"
label(data$ts38_o)="Occlusal"
label(data$ts38_m)="Mesial"
label(data$ts38_b)="Buccal"
label(data$ts38_d)="Distal"
label(data$ts38_l)="Lingual"
label(data$ts38)="Tooth status 38"
label(data$others_38)="Others 38"
label(data$pd37_db)="Disto buccal"
label(data$pd37_mid_b)="Mid buccal"
label(data$pd37_mes_b)="Mesio buccal"
label(data$pd37_dl)="Disto lingual"
label(data$pd37_mid_l)="Mid lingual"
label(data$pd37_mes_l)="Mesio lingual"
label(data$bop37)="37 BOP"
label(data$rc37_db)="Disto buccal"
label(data$rc37_mid_b)="Mid buccal"
label(data$rc37_mes_b)="Mesio buccal"
label(data$rc37_dl)="Disto lingual"
label(data$rc37_mid_l)="Mid lingual"
label(data$rc37_mes_l)="Mesio lingual"
label(data$ts37_o)="Occlusal"
label(data$ts37_m)="Mesial"
label(data$ts37_b)="Buccal"
label(data$ts37_d)="Distal"
label(data$ts37_l)="Lingual"
label(data$ts37)="Tooth status 37"
label(data$others_37)="Others 37"
label(data$pd36_db)="Disto buccal"
label(data$pd36_mid_b)="Mid buccal"
label(data$pd36_mes_b)="Mesio buccal"
label(data$pd36_dl)="Disto lingual"
label(data$pd36_mid_l)="Mid lingual"
label(data$pd36_mes_l)="Mesio lingual"
label(data$bop36)="36 BOP"
label(data$rc36_db)="Disto buccal"
label(data$rc36_mid_b)="Mid buccal"
label(data$rc36_mes_b)="Mesio buccal"
label(data$rc36_dl)="Disto lingual"
label(data$rc36_mid_l)="Mid lingual"
label(data$rc36_mes_l)="Mesio lingual"
label(data$ts36_o)="Occlusal"
label(data$ts36_m)="Mesial"
label(data$ts36_b)="Buccal"
label(data$ts36_d)="Distal"
label(data$ts36_l)="Lingual"
label(data$ts36)="Tooth status 36"
label(data$others_36)="Others 36"
label(data$pd35_db)="Disto buccal"
label(data$pd35_mid_b)="Mid buccal"
label(data$pd35_mes_b)="Mesio buccal"
label(data$pd35_dl)="Disto lingual"
label(data$pd35_mid_l)="Mid lingual"
label(data$pd35_mes_l)="Mesio lingual"
label(data$bop35)="35 BOP"
label(data$rc35_db)="Disto buccal"
label(data$rc35_mid_b)="Mid buccal"
label(data$rc35_mes_b)="Mesio buccal"
label(data$rc35_dl)="Disto lingual"
label(data$rc35_mid_l)="Mid lingual"
label(data$rc35_mes_l)="Mesio lingual"
label(data$ts35_o)="Occlusal"
label(data$ts35_m)="Mesial"
label(data$ts35_b)="Buccal"
label(data$ts35_d)="Distal"
label(data$ts35_l)="Lingual"
label(data$ts35)="Tooth status 35"
label(data$others_35)="Others 35"
label(data$pd34_db)="Disto buccal"
label(data$pd34_mid_b)="Mid buccal"
label(data$pd34_mes_b)="Mesio buccal"
label(data$pd34_dl)="Disto lingual"
label(data$pd34_mid_l)="Mid lingual"
label(data$pd34_mes_l)="Mesio lingual"
label(data$bop34)="34 BOP"
label(data$rc34_db)="Disto buccal"
label(data$rc34_mid_b)="Mid buccal"
label(data$rc34_mes_b)="Mesio buccal"
label(data$rc34_dl)="Disto lingual"
label(data$rc34_mid_l)="Mid lingual"
label(data$rc34_mes_l)="Mesio lingual"
label(data$ts34_o)="Occlusal"
label(data$ts34_m)="Mesial"
label(data$ts34_b)="Buccal"
label(data$ts34_d)="Distal"
label(data$ts34_l)="Lingual"
label(data$ts34)="Tooth status 34"
label(data$others_34)="Others 34"
label(data$pd33_db)="Disto buccal"
label(data$pd33_mid_b)="Mid buccal"
label(data$pd33_mes_b)="Mesio buccal"
label(data$pd33_dl)="Disto lingual"
label(data$pd33_mid_l)="Mid lingual"
label(data$pd33_mes_l)="Mesio lingual"
label(data$bop33)="33 BOP"
label(data$rc33_db)="Disto buccal"
label(data$rc33_mid_b)="Mid buccal"
label(data$rc33_mes_b)="Mesio buccal"
label(data$rc33_dl)="Disto lingual"
label(data$rc33_mid_l)="Mid lingual"
label(data$rc33_mes_l)="Mesio lingual"
label(data$ts33_o)="Occlusal"
label(data$ts33_m)="Mesial"
label(data$ts33_b)="Buccal"
label(data$ts33_d)="Distal"
label(data$ts33_l)="LIngual"
label(data$ts33)="Tooth status 33"
label(data$others_33)="Others 33"
label(data$pd32_db)="Disto buccal"
label(data$pd32_mid_b)="Mid buccal"
label(data$pd32_mes_b)="Mesio buccal"
label(data$pd32_dl)="Disto lingual"
label(data$pd32_mid_l)="Mid lingual"
label(data$pd32_mes_l)="Mesio lingual"
label(data$bop32)="32 BOP"
label(data$rc32_db)="Disto buccal"
label(data$rc32_mid_b)="Mid buccal"
label(data$rc32_mes_b)="Mesio buccal"
label(data$rc32_dl)="Disto lingual"
label(data$rc32_mid_l)="MId lingual"
label(data$rc32_mes_l)="Mesio lingual"
label(data$ts32_o)="Occlusal"
label(data$ts32_m)="Mesial"
label(data$ts32_b)="Buccal"
label(data$ts32_d)="Distal"
label(data$ts32_l)="Lingual"
label(data$ts32)="Tooth status 32"
label(data$others_32)="Others 32"
label(data$pd31_db)="Disto buccal"
label(data$pd31_mid_b)="Mid buccal"
label(data$pd31_mes_b)="Mesio buccal"
label(data$pd31_dl)="Disto lingual"
label(data$pd31_mid_l)="Mid lingual"
label(data$pd31_mes_l)="Mesio lingual"
label(data$bop31)="31 BOP"
label(data$rc31_db)="Disto buccal"
label(data$rc31_mid_b)="Mid buccal"
label(data$rc31_mes_b)="Mesio buccal"
label(data$rc31_dl)="Disto lingual"
label(data$rc31_mid_l)="Mid lingual"
label(data$rc31_mes_l)="Mesio lingual"
label(data$ts31_o)="Occlusal"
label(data$ts31_m)="Mesial"
label(data$ts31_b)="Buccal"
label(data$ts31_d)="Distal"
label(data$ts31_l)="Lingual"
label(data$ts31)="Tooth status 31"
label(data$others_31)="Others 31"
label(data$pd41_db)="Disto buccal"
label(data$pd41_mid_b)="Mid buccal"
label(data$pd41_mes_b)="Mesio buccal"
label(data$pd41_dl)="Disto lingual"
label(data$pd41_mid_l)="Mid lingual"
label(data$pd41_mes_l)="Mesio lingual"
label(data$bop41)="41 BOP"
label(data$rc41_db)="Disto buccal"
label(data$rc41_mid_b)="Mid buccal"
label(data$rc41_mes_b)="Mesio buccal"
label(data$rc41_dl)="Disto lingual"
label(data$rc41_mid_l)="Mid lingual"
label(data$rc41_mes_l)="Mesio lingual"
label(data$ts41_o)="Occlusal"
label(data$ts41_m)="Mesial"
label(data$ts41_b)="Buccal"
label(data$ts41_d)="Distal"
label(data$ts41_l)="Lingual"
label(data$ts41)="Tooth status 41"
label(data$others_41)="Others 41"
label(data$pd42_db)="Disto buccal"
label(data$pd42_mid_b)="Mid buccal"
label(data$pd42_mes_b)="Mesio buccal"
label(data$pd42_dl)="Disto lingual"
label(data$pd42_mid_l)="Mid lingual"
label(data$pd42_mes_l)="Mesio lingual"
label(data$bop42)="42 BOP"
label(data$rc42_db)="Disto buccal"
label(data$rc42_mid_b)="Mid buccal"
label(data$rc42_mes_b)="Mesio buccal"
label(data$rc42_dl)="Disto lingual"
label(data$rc42_mid_l)="Mid lingual"
label(data$rc42_mes_l)="Mesio lingual"
label(data$ts42_o)="Occlusal"
label(data$ts42_m)="Mesial"
label(data$ts42_b)="Buccal"
label(data$ts42_d)="Distal"
label(data$ts42_l)="Lingual"
label(data$ts42)="Tooth status 42"
label(data$others_42)="Others 42"
label(data$pd43_db)="Disto buccal"
label(data$pd43_mid_b)="Mid buccal"
label(data$pd43_mes_b)="Mesio buccal"
label(data$pd43_dl)="Disto lingual"
label(data$pd43_mid_l)="Mid lingual"
label(data$pd43_mes_l)="Mesio lingual"
label(data$bop43)="43 BOP"
label(data$rc43_db)="Disto buccal"
label(data$rc43_mid_b)="Mid buccal"
label(data$rc43_mes_b)="Mesio buccal"
label(data$rc43_dl)="Disto lingual"
label(data$rc43_mid_l)="Mid lingual"
label(data$rc43_mes_l)="Mesio lingual"
label(data$ts43_o)="Occlusal"
label(data$ts43_m)="Mesial"
label(data$ts43_b)="Buccal"
label(data$ts43_d)="Distal"
label(data$ts43_l)="Lingual"
label(data$ts43)="Tooth status 43"
label(data$others_43)="Others 43"
label(data$pd44_db)="Disto buccal"
label(data$pd44_mid_b)="Mid buccal"
label(data$pd44_mes_b)="Mesio buccal"
label(data$pd44_dl)="Disto lingual"
label(data$pd44_mid_l)="Mid lingual"
label(data$pd44_mes_l)="Mesio lingual"
label(data$bop44)="44 BOP"
label(data$rc44_db)="Disto buccal"
label(data$rc44_mid_b)="Mid buccal"
label(data$rc44_mes_b)="Mesio buccal"
label(data$rc44_dl)="Disto lingual"
label(data$rc44_mid_l)="Mid lingual"
label(data$rc44_mes_l)="Mesio lingual"
label(data$ts44_o)="Occlusal"
label(data$ts44_m)="Mesial"
label(data$ts44_b)="Buccal"
label(data$ts44_d)="Distal"
label(data$ts44_l)="Lingual"
label(data$ts44)="Tooth status 44"
label(data$others_44)="Others 44"
label(data$pd45_db)="Disto buccal"
label(data$pd45_mid_b)="Mid buccal"
label(data$pd45_mes_b)="Mesio buccal"
label(data$pd45_dl)="Disto lingual"
label(data$pd45_mid_l)="Mid lingual"
label(data$pd45_mes_l)="Mesio lingual"
label(data$bop45)="45 BOP"
label(data$rc45_db)="Disto buccal"
label(data$rc45_mid_b)="Mid buccal"
label(data$rc45_mes_b)="Mesio buccal"
label(data$rc45_dl)="Disto lingual"
label(data$rc45_mid_l)="Mid lingual"
label(data$rc45_mes_l)="Mesio lingual"
label(data$ts45_o)="Occlusal"
label(data$ts45_m)="Mesial"
label(data$ts45_b)="Buccal"
label(data$ts45_d)="Distal"
label(data$ts45_l)="Lingual"
label(data$ts45)="Tooth status 45"
label(data$others_45)="Others 45"
label(data$pd46_db)="Disto buccal"
label(data$pd46_mid_b)="Mid buccal"
label(data$pd46_mes_b)="Mesio buccal"
label(data$pd46_dl)="Disto lingual"
label(data$pd46_mid_l)="Mid lingual"
label(data$pd46_mes_l)="Mesio lingual"
label(data$bop46)="46 BOP"
label(data$rc46_db)="Disto buccal"
label(data$rc46_mid_b)="Mid buccal"
label(data$rc46_mes_b)="Mesio buccal"
label(data$rc46_dl)="Disto lingual"
label(data$rc46_mid_l)="Mid lingual"
label(data$rc46_mes_l)="Mesio lingual"
label(data$ts46_o)="Occlusal"
label(data$ts46_m)="Mesial"
label(data$ts46_b)="Buccal"
label(data$ts46_d)="Distal"
label(data$ts46_l)="Lingual"
label(data$ts46)="Tooth status 46"
label(data$others_46)="Others 46"
label(data$pd47_db)="Disto buccal"
label(data$pd47_mid_b)="Mid buccal"
label(data$pd47_mes_b)="Mesio buccal"
label(data$pd47_dl)="Disto lingual"
label(data$pd47_mid_l)="Mid lingual"
label(data$pd47_mes_l)="Mesio lingual"
label(data$bop47)="47 BOP"
label(data$rc47_db)="Disto buccal"
label(data$rc47_mid_b)="Mid buccal"
label(data$rc47_mes_b)="Mesio buccal"
label(data$rc47_dl)="Disto lingual"
label(data$rc47_mid_l)="Mid lingual"
label(data$rc47_mes_l)="Mesio lingual"
label(data$ts47_o)="Occlusal"
label(data$ts47_m)="Mesial"
label(data$ts47_b)="Buccal"
label(data$ts47_d)="Distal"
label(data$ts47_l)="Lingual"
label(data$ts47)="Tooth status 47"
label(data$others_47)="Others 47"
label(data$pd48_db)="Disto buccal"
label(data$pd48_mid_b)="Mid buccal"
label(data$pd48_mes_b)="Mesio buccal"
label(data$pd48_dl)="Disto lingual"
label(data$pd48_mid_l)="Mid lingual"
label(data$pd48_mes_l)="Mesio lingual"
label(data$bop48)="48 BOP"
label(data$rc48_db)="Disto buccal"
label(data$rc48_mid_b)="Mid buccal"
label(data$rc48_mes_b)="Mesio buccal"
label(data$rc48_dl)="Disto lingual"
label(data$rc48_mid_l)="Mid lingual"
label(data$rc48_mes_l)="Mesio lingual"
label(data$ts48_o)="Occlusal"
label(data$ts48_m)="Mesial"
label(data$ts48_b)="Buccal"
label(data$ts48_d)="Distal"
label(data$ts48_l)="Lingual"
label(data$ts48)="Tooth status 48"
label(data$others_48)="Others 48"
label(data$dental_diagnosis)="Dental Diagnosis"
label(data$dental_referral)="Details of referral"
label(data$referral_center)="Referral Center"
label(data$treatment)="Treatment details"
data$j_clinical_examination_complete <- NULL

label(data$diagnosis___1)="Diagnosis None"
label(data$diagnosis___2)="Rheumatic fever"
label(data$diagnosis___3)="Kidney disease"
label(data$diagnosis___4)="Heart condition"
label(data$diagnosis___5)="Hepatitis"
label(data$diagnosis___6)="Prosthetic limb/heart valve)"
label(data$diagnosis___7)="Bleeding disorder"
label(data$diagnosis___8)="Diabetes"
label(data$diagnosis___9)="Other"
label(data$diagnosis_other)="Other diagnosiS"
label(data$meds)="Medication"
label(data$hba1c)="HbA1C (%)"
label(data$crp)="CRP"
label(data$crp_val)="CRP > 5)"
label(data$lipid_chol)="Lipids TC"
label(data$lipid_ldl)="Lipids LDL"
label(data$lipid_hdl)="Lipids HDL"
label(data$lipid_nonhdl)="Lipids non-HDL"
label(data$lipids_cholhdl_ratio)="Lipids cholesterol:HDL ratio"
label(data$acr)="ACR"
label(data$acr_alb)="ACR - Albumin"
label(data$acr_creat)="ACR - Creatinine"
data$k_point_of_care_testing_complete <- NULL

#Setting Factors(will create new variable for factors)
data$ind_indentity.factor = factor(data$ind_indentity,levels=c("1","2","3","4"))
data$education.factor = factor(data$education,levels=c("1","2","3","4","5"))
data$income.factor = factor(data$income,levels=c("1","2","3"))
data$healthcare_card.factor = factor(data$healthcare_card,levels=c("1","2","3"))
data$car_own.factor = factor(data$car_own,levels=c("1","2","3"))
#data$a_background_information_complete.factor = factor(data$a_background_information_complete,levels=c("0","1","2"))
data$smoker.factor = factor(data$smoker,levels=c("1","2","3"))
data$smoking_history.factor = factor(data$smoking_history,levels=c("1","2","3"))
data$chew_tobacco.factor = factor(data$chew_tobacco,levels=c("1","2","3"))
data$drink_alcohol.factor = factor(data$drink_alcohol,levels=c("1","2","3","4"))
data$drinks_number.factor = factor(data$drinks_number,levels=c("1","2","3","4"))
data$non_tobacco.factor = factor(data$non_tobacco,levels=c("1","2","3"))
data$prescip_drugs.factor = factor(data$prescip_drugs,levels=c("1","2","3"))
#data$b_tobacco_and_alcohol_consumption_complete.factor = factor(data$b_tobacco_and_alcohol_consumption_complete,levels=c("0","1","2"))
data$gen_health_rating.factor = factor(data$gen_health_rating,levels=c("1","2","3","4","5"))
data$oral_health_rating.factor = factor(data$oral_health_rating,levels=c("1","2","3","4","5"))
#data$c_self_rated_health_complete.factor = factor(data$c_self_rated_health_complete,levels=c("0","1","2"))
data$last_dent_visit.factor = factor(data$last_dent_visit,levels=c("1","2"))
data$dentist_reason.factor = factor(data$dentist_reason,levels=c("1","2"))
data$dentist_cost.factor = factor(data$dentist_cost,levels=c("1","0"))
data$pay_100_dollar.factor = factor(data$pay_100_dollar,levels=c("1","2","3","4","5"))
#data$d_dental_behaviours_complete.factor = factor(data$d_dental_behaviours_complete,levels=c("0","1","2"))
data$prounc.factor = factor(data$prounc,levels=c("1","2","3","4","5"))
data$taste.factor = factor(data$taste,levels=c("1","2","3","4","5"))
data$pain.factor = factor(data$pain,levels=c("1","2","3","4","5"))
data$uncomf.factor = factor(data$uncomf,levels=c("1","2","3","4","5"))
data$self_concious.factor = factor(data$self_concious,levels=c("1","2","3","4","5"))
data$tense.factor = factor(data$tense,levels=c("1","2","3","4","5"))
data$diet.factor = factor(data$diet,levels=c("1","2","3","4","5"))
data$meals_interupt.factor = factor(data$meals_interupt,levels=c("1","2","3","4","5"))
data$relax_difficult.factor = factor(data$relax_difficult,levels=c("1","2","3","4","5"))
data$embarrassed.factor = factor(data$embarrassed,levels=c("1","2","3","4","5"))
data$irritable.factor = factor(data$irritable,levels=c("1","2","3","4","5"))
data$job_difficult.factor = factor(data$job_difficult,levels=c("1","2","3","4","5"))
data$unble_functon.factor = factor(data$unble_functon,levels=c("1","2","3","4","5"))
#data$e_troubles_from_dental_problem_complete.factor = factor(data$e_troubles_from_dental_problem_complete,levels=c("0","1","2"))
data$walking.factor = factor(data$walking,levels=c("1","2","3","4","5"))
data$self_care.factor = factor(data$self_care,levels=c("1","2","3","4"))
data$activities.factor = factor(data$activities,levels=c("1","2","3","4","5"))
data$discomfort.factor = factor(data$discomfort,levels=c("1","2","3","4","5"))
data$anxiety_depression.factor = factor(data$anxiety_depression,levels=c("1","2","3","4","5"))
#data$f_general_quality_of_life_complete.factor = factor(data$f_general_quality_of_life_complete,levels=c("0","1","2"))
data$feeling_scared.factor = factor(data$feeling_scared,levels=c("1","2","3","4","5","6"))
data$feeling_hopeless.factor = factor(data$feeling_hopeless,levels=c("1","2","3","4","5","6"))
data$feeling_restless.factor = factor(data$feeling_restless,levels=c("1","2","3","4","5","6"))
data$feeling_depressed.factor = factor(data$feeling_depressed,levels=c("1","2","3","4","5","6"))
data$too_hard.factor = factor(data$too_hard,levels=c("1","2","3","4","5","6"))
data$feeling_worthless.factor = factor(data$feeling_worthless,levels=c("1","2","3","4","5","6"))
data$feeling_in_control.factor = factor(data$feeling_in_control,levels=c("1","2","3","4"))
data$fix_problems.factor = factor(data$fix_problems,levels=c("1","2","3","4"))
data$can_change.factor = factor(data$can_change,levels=c("1","2","3","4"))
data$nothing_better.factor = factor(data$nothing_better,levels=c("1","2","3","4"))
data$no_one_listening.factor = factor(data$no_one_listening,levels=c("1","2","3","4"))
data$make_decisions.factor = factor(data$make_decisions,levels=c("1","2","3","4"))
data$do_anything.factor = factor(data$do_anything,levels=c("1","2","3","4"))
data$weak_spirit.factor = factor(data$weak_spirit,levels=c("1","2","3","4"))
data$drinking_often.factor = factor(data$drinking_often,levels=c("1","2","3","4"))
data$feeling_homesick.factor = factor(data$feeling_homesick,levels=c("1","2","3","4"))
data$feeling_angry.factor = factor(data$feeling_angry,levels=c("1","2","3","4"))
data$feeling_worried.factor = factor(data$feeling_worried,levels=c("1","2","3","4"))
data$thinking_about_worry.factor = factor(data$thinking_about_worry,levels=c("1","2","3","4"))
data$feeling_cranky.factor = factor(data$feeling_cranky,levels=c("1","2","3","4"))
#data$g_mental_and_emotional_wellbeing_complete.factor = factor(data$g_mental_and_emotional_wellbeing_complete,levels=c("0","1","2"))
data$fruit_serving.factor = factor(data$fruit_serving,levels=c("1","2","3","4","5","6","7","8"))
data$juice_serving.factor = factor(data$juice_serving,levels=c("1","2","3","4","5","6","7","8"))
data$sweetened_drink.factor = factor(data$sweetened_drink,levels=c("1","2","3","4","5","6","7","8"))
data$diet_drink.factor = factor(data$diet_drink,levels=c("1","2","3","4","5","6","7","8"))
data$cake_serving.factor = factor(data$cake_serving,levels=c("1","2","3","4","5","6","7","8"))
data$sugar_serving.factor = factor(data$sugar_serving,levels=c("1","2","3","4","5","6","7","8"))
data$confectionery_serving.factor = factor(data$confectionery_serving,levels=c("1","2","3","4","5","6","7","8"))
data$syrups_serving.factor = factor(data$syrups_serving,levels=c("1","2","3","4","5","6","7","8"))
data$bars_serving.factor = factor(data$bars_serving,levels=c("1","2","3","4","5","6","7","8"))
data$vigorous_activity.factor = factor(data$vigorous_activity,levels=c("1","2","3","4","5","6","7","8"))
data$time_vigorous.factor = factor(data$time_vigorous,levels=c("1","2","3","4","5","6","7","8"))
data$moderate_activity.factor = factor(data$moderate_activity,levels=c("1","2","3","4","5","6","7","8"))
data$time_moderate.factor = factor(data$time_moderate,levels=c("1","2","3","4","5","6","7","8"))
#data$h_diet_and_exercise_complete.factor = factor(data$h_diet_and_exercise_complete,levels=c("0","1","2"))
data$clinician.factor = factor(data$clinician,levels=c("1","2","3","4"))
data$assessor.factor = factor(data$assessor,levels=c("1","2","3","4","5","6","7","8"))
data$location.factor = factor(data$location,levels=c("1","2","3","4","5"))
data$buccal_mucosa.factor = factor(data$buccal_mucosa,levels=c("1","2","3","4","5"))
data$lingual_mucosa.factor = factor(data$lingual_mucosa,levels=c("1","2","3","4","5"))
data$lip_mucosa.factor = factor(data$lip_mucosa,levels=c("1","2","3","4","5"))
data$tongue.factor = factor(data$tongue,levels=c("1","2","3","4","5"))
data$palate.factor = factor(data$palate,levels=c("1","2","3","4","5"))
data$calculus_18.factor = factor(data$calculus_18,levels=c("1","2","3","4","5"))
data$calculus_11.factor = factor(data$calculus_11,levels=c("1","2","3","4","5"))
data$calculus_26.factor = factor(data$calculus_26,levels=c("1","2","3","4","5"))
data$calculus_36.factor = factor(data$calculus_36,levels=c("1","2","3","4","5"))
data$calculus_31.factor = factor(data$calculus_31,levels=c("1","2","3","4","5"))
data$calculus_46.factor = factor(data$calculus_46,levels=c("1","2","3","4","5"))
data$plaque_16.factor = factor(data$plaque_16,levels=c("1","2","3","4","5"))
data$plaque_11.factor = factor(data$plaque_11,levels=c("1","2","3","4","5"))
data$plaque_26.factor = factor(data$plaque_26,levels=c("1","2","3","4","5"))
data$plaque_36.factor = factor(data$plaque_36,levels=c("1","2","3","4","5"))
data$plaque_31.factor = factor(data$plaque_31,levels=c("1","2","3","4","5"))
data$plaque_46.factor = factor(data$plaque_46,levels=c("1","2","3","4","5"))
data$samples_collected___1.factor = factor(data$samples_collected___1,levels=c("0","1"))
data$samples_collected___2.factor = factor(data$samples_collected___2,levels=c("0","1"))
data$samples_collected___3.factor = factor(data$samples_collected___3,levels=c("0","1"))
data$varnish_application.factor = factor(data$varnish_application,levels=c("1","0"))
data$bop18.factor = factor(data$bop18,levels=c("1","2"))
data$bop17.factor = factor(data$bop17,levels=c("1","2"))
data$bop16.factor = factor(data$bop16,levels=c("1","2"))
data$bop15.factor = factor(data$bop15,levels=c("1","2"))
data$bop14.factor = factor(data$bop14,levels=c("1","2"))
data$bop13.factor = factor(data$bop13,levels=c("1","2"))
data$bop12.factor = factor(data$bop12,levels=c("1","2"))
data$bop11.factor = factor(data$bop11,levels=c("1","2"))
data$bop21.factor = factor(data$bop21,levels=c("1","2"))
data$bop22.factor = factor(data$bop22,levels=c("1","2"))
data$bop23.factor = factor(data$bop23,levels=c("1","2"))
data$bop24.factor = factor(data$bop24,levels=c("1","2"))
data$bop25.factor = factor(data$bop25,levels=c("1","2"))
data$bop26.factor = factor(data$bop26,levels=c("1","2"))
data$bop27.factor = factor(data$bop27,levels=c("1","2"))
data$bop28.factor = factor(data$bop28,levels=c("1","2"))
data$bop38.factor = factor(data$bop38,levels=c("1","2"))
data$bop37.factor = factor(data$bop37,levels=c("1","2"))
data$bop36.factor = factor(data$bop36,levels=c("1","2"))
data$bop35.factor = factor(data$bop35,levels=c("1","2"))
data$bop34.factor = factor(data$bop34,levels=c("1","2"))
data$bop33.factor = factor(data$bop33,levels=c("1","2"))
data$bop32.factor = factor(data$bop32,levels=c("1","2"))
data$bop31.factor = factor(data$bop31,levels=c("1","2"))
data$bop41.factor = factor(data$bop41,levels=c("1","2"))
data$bop42.factor = factor(data$bop42,levels=c("1","2"))
data$bop43.factor = factor(data$bop43,levels=c("1","2"))
data$bop44.factor = factor(data$bop44,levels=c("1","2"))
data$bop45.factor = factor(data$bop45,levels=c("1","2"))
data$bop46.factor = factor(data$bop46,levels=c("1","2"))
data$bop47.factor = factor(data$bop47,levels=c("1","2"))
data$bop48.factor = factor(data$bop48,levels=c("1","2"))
data$dental_referral.factor = factor(data$dental_referral,levels=c("1","2","3","4"))
data$referral_center.factor = factor(data$referral_center,levels=c("1","2","3","4"))
#data$j_clinical_examination_complete.factor = factor(data$j_clinical_examination_complete,levels=c("0","1","2"))
data$diagnosis___1.factor = factor(data$diagnosis___1,levels=c("0","1"))
data$diagnosis___2.factor = factor(data$diagnosis___2,levels=c("0","1"))
data$diagnosis___3.factor = factor(data$diagnosis___3,levels=c("0","1"))
data$diagnosis___4.factor = factor(data$diagnosis___4,levels=c("0","1"))
data$diagnosis___5.factor = factor(data$diagnosis___5,levels=c("0","1"))
data$diagnosis___6.factor = factor(data$diagnosis___6,levels=c("0","1"))
data$diagnosis___7.factor = factor(data$diagnosis___7,levels=c("0","1"))
data$diagnosis___8.factor = factor(data$diagnosis___8,levels=c("0","1"))
data$diagnosis___9.factor = factor(data$diagnosis___9,levels=c("0","1"))
data$crp.factor = factor(data$crp,levels=c("1","2","3","4"))
#data$k_point_of_care_testing_complete.factor = factor(data$k_point_of_care_testing_complete,levels=c("0","1","2"))

levels(data$ind_indentity.factor)=c("Aboriginal","Torres Strait Islander","Both","Other")
levels(data$education.factor)=c("No schooling","Primary school","High school","Trade or TAFE","University")
levels(data$income.factor)=c("Job","Centrelink payment","Other")
levels(data$healthcare_card.factor)=c("Yes","No","Dont know")
levels(data$car_own.factor)=c("Yes","No","Dont know")

levels(data$smoker.factor)=c("Yes","No","Rather not say")
levels(data$smoking_history.factor)=c("Yes","I dont smoke now, but I used to","Never")
levels(data$chew_tobacco.factor)=c("Yes","No","Rather not say")
levels(data$drink_alcohol.factor)=c("Daily","Weekly","Monthly","Never")
levels(data$drinks_number.factor)=c("20+ Alcoholic drinks","8-19 Alcoholic drinks","1-7 Alcoholic drinks","No/occasional alcoholic drink")
levels(data$non_tobacco.factor)=c("I currently smoke non-tobacco substance","I dont smoke non-tobacco substances now but I used to","I have never smoked non-tobacco substances")
levels(data$prescip_drugs.factor)=c("I currently use non-prescription drugs","I dont use non-prescription drugs now but I used to","i have never used non-prescription drugs")

levels(data$gen_health_rating.factor)=c("Excellent","Very good","Good","Fair","Poor")
levels(data$oral_health_rating.factor)=c("Excellent","Very good","Good","Fair","Poor")

levels(data$last_dent_visit.factor)=c("Less than one year ago","More than one year ago")
levels(data$dentist_reason.factor)=c("Problem","Check-up")
levels(data$dentist_cost.factor)=c("Yes","No")
levels(data$pay_100_dollar.factor)=c("Not hard at all","Not very hard","A little bit hard","Very hard","Could not pay")

levels(data$prounc.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$taste.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$pain.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$uncomf.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$self_concious.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$tense.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$diet.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$meals_interupt.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$relax_difficult.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$embarrassed.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$irritable.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$job_difficult.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")
levels(data$unble_functon.factor)=c("Very often","Fairly often","Occasionally","Hardly ever","Never")

levels(data$walking.factor)=c("I have no problems walking about","I have slight problems walking about","I have moderate problems walking about","I have severe problems walking about","I am unable to walk about")
levels(data$self_care.factor)=c("I have no problems washing or dressing myself","I have slight problems washing or dressing myself","I have moderate problems washing or dressing myself","I am unable to wash or dress myself")
levels(data$activities.factor)=c("I have no problems doing my usual activities","I have slight problems doing my usual activities","I have moderate problems doing my usual activities","I have severe problems doing my usual activities","I am unable to do my usual activities")
levels(data$discomfort.factor)=c("I have no pain or discomfort","I have slight pain or discomfort","I have moderate pain or discomfort","I have severe pain or discomfort","I have extreme pain or discomfort")
levels(data$anxiety_depression.factor)=c("I am not anxious or depressed","I am slightly anxious or depressed","I am moderately anxious or depressed","I am severely anxious or depressed","I am extremely anxious or depressed")

levels(data$feeling_scared.factor)=c("None of the time","A little of the time","Some of the time","Most of the time","All of the time","Prefer not to say")
levels(data$feeling_hopeless.factor)=c("None of the time","A little of the time","Some of the time","Most of the time","All of the time","Prefer not to say")
levels(data$feeling_restless.factor)=c("None of the time","A little of the time","Some of the time","Most of the time","All of the time","Prefer not to say")
levels(data$feeling_depressed.factor)=c("None of the time","A little of the time","Some of the time","Most of the time","All of the time","Prefer not to say")
levels(data$too_hard.factor)=c("None of the time","A little of the time","Some of the time","Most of the time","All of the time","Prefer not to say")
levels(data$feeling_worthless.factor)=c("None of the time","A little of the time","Some of the time","Most of the time","All of the time","Prefer not to say")
levels(data$feeling_in_control.factor)=c("Not at all","Sometimes","Most or all of the time","Prefer not to say")
levels(data$fix_problems.factor)=c("Not at all","Sometimes","Most or all of the time","Prefer not to say")
levels(data$can_change.factor)=c("Not at all","Sometimes","Most or all of the time","Prefer not to say")
levels(data$nothing_better.factor)=c("Not at all","Sometimes","Most or all of the time","Prefer not to say")
levels(data$no_one_listening.factor)=c("Not at all","Sometimes","Most or all of the time","Prefer not to say")
levels(data$make_decisions.factor)=c("Not at all","Sometimes","Most or all of the time","Prefer not to say")
levels(data$do_anything.factor)=c("Not at all","Sometimes","Most or all of the time","Prefer not to say")
levels(data$weak_spirit.factor)=c("No","A little bit","A lot","Prefer not to say")
levels(data$drinking_often.factor)=c("No","A little more","A lot more","Prefer not to say")
levels(data$feeling_homesick.factor)=c("No","Sometimes","Most of the time","Prefer not to say")
levels(data$feeling_angry.factor)=c("No","A little bit","A lot","Prefer not to say")
levels(data$feeling_worried.factor)=c("No","Sometimes","Most of the time","Prefer not to say")
levels(data$thinking_about_worry.factor)=c("No","Sometimes","Most of the time","Prefer not to say")
levels(data$feeling_cranky.factor)=c("No","A little bit","A lot","Prefer not to say")

levels(data$fruit_serving.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$juice_serving.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$sweetened_drink.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$diet_drink.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$cake_serving.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$sugar_serving.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$confectionery_serving.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$syrups_serving.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$bars_serving.factor)=c("None","Less than 1 serving","1 serving","2 servings","3 servings","4 servings","5 servings","6+ servings")
levels(data$vigorous_activity.factor)=c("None","1 time","2 times","3 times","4 times","5 times","6 times","7+ times")
levels(data$time_vigorous.factor)=c("Less than 30 minutes","30 minutes to 1 hour","1-2 hours","2-3 hours","3-4 hours","4-5 hours","5-6 hours","6+ hours")
levels(data$moderate_activity.factor)=c("None","1 time","2 times","3 times","4 times","5 times","6 times","7+ times")
levels(data$time_moderate.factor)=c("Less than 30 minutes","30 minutes to 1 hour","1-2 hours","2-3 hours","3-4 hours","4-5 hours","5-6 hours","6+ hours")

levels(data$clinician.factor)=c("SN","KK","GHS","SS")
levels(data$assessor.factor)=c("GLG","JH","GB","MC","SN","KK","MT","PHS")
levels(data$location.factor)=c("Dental Clinic","Clinical Research facility","Home","Other (eg. School. Community Centre)","None")
levels(data$buccal_mucosa.factor)=c("Healthy mucosa","Draining sinus","Malignancy/Ulcer suspected","Tumour","Any other mucosal lesion")
levels(data$lingual_mucosa.factor)=c("Healthy mucosa","Draining sinus","Malignancy/Ulcer suspected","Tumour","Any other mucosal lesion")
levels(data$lip_mucosa.factor)=c("Healthy mucosa","Draining sinus","Malignancy/Ulcer suspected","Tumour","Any other mucosal lesion")
levels(data$tongue.factor)=c("Healthy mucosa","Draining sinus","Malignancy/Ulcer suspected","Tumour","Any other mucosal lesion")
levels(data$palate.factor)=c("Healthy mucosa","Draining sinus","Malignancy/Ulcer suspected","Tumour","Any other mucosal lesion")
levels(data$calculus_18.factor)=c("0 None","1","2","3","Teeth Absent")
levels(data$calculus_11.factor)=c("0 None","1","2","3","Teeth Absent")
levels(data$calculus_26.factor)=c("0 None","1","2","3","Teeth Absent")
levels(data$calculus_36.factor)=c("0 None","1","2","3","Teeth Absent")
levels(data$calculus_31.factor)=c("0 None","1","2","3","Teeth Absent")
levels(data$calculus_46.factor)=c("0 None","1","2","3","Teeth Absent")
levels(data$plaque_16.factor)=c("0 None","1 A thin film","2 Visible soft deposit","3 Abundance of soft matter","Teeth Absent")
levels(data$plaque_11.factor)=c("0 None","1 A thin film","2 Visible soft deposit","3 Abundance of soft matter","Teeth Absent")
levels(data$plaque_26.factor)=c("0 None","1 A thin film","2 Visible soft deposit","3 Abundance of soft matter","Teeth Absent")
levels(data$plaque_36.factor)=c("0 None","1 A thin film","2 Visible soft deposit","3 Abundance of soft matter","Teeth Absent")
levels(data$plaque_31.factor)=c("0 None","1 A thin film","2 Visible soft deposit","3 Abundance of soft matter","Teeth Absent")
levels(data$plaque_46.factor)=c("0 None","1 A thin film","2 Visible soft deposit","3 Abundance of soft matter","Teeth Absent")
levels(data$samples_collected___1.factor)=c("Unchecked","Checked")
levels(data$samples_collected___2.factor)=c("Unchecked","Checked")
levels(data$samples_collected___3.factor)=c("Unchecked","Checked")
levels(data$varnish_application.factor)=c("Yes","No")
levels(data$bop18.factor)=c("Present","Absent")
levels(data$bop17.factor)=c("Present","Absent")
levels(data$bop16.factor)=c("Present","Absent")
levels(data$bop15.factor)=c("Present","Absent")
levels(data$bop14.factor)=c("Present","Absent")
levels(data$bop13.factor)=c("Present","Absent")
levels(data$bop12.factor)=c("Present","Absent")
levels(data$bop11.factor)=c("Present","Absent")
levels(data$bop21.factor)=c("Present","Absent")
levels(data$bop22.factor)=c("Present","Absent")
levels(data$bop23.factor)=c("Present","Absent")
levels(data$bop24.factor)=c("Present","Absent")
levels(data$bop25.factor)=c("Present","Absent")
levels(data$bop26.factor)=c("Present","Absent")
levels(data$bop27.factor)=c("Present","Absent")
levels(data$bop28.factor)=c("Present","Absent")
levels(data$bop38.factor)=c("Present","Absent")
levels(data$bop37.factor)=c("Present","Absent")
levels(data$bop36.factor)=c("Present","Absent")
levels(data$bop35.factor)=c("Present","Absent")
levels(data$bop34.factor)=c("Present","Absent")
levels(data$bop33.factor)=c("Present","Absent")
levels(data$bop32.factor)=c("Present","Absent")
levels(data$bop31.factor)=c("Present","Absent")
levels(data$bop41.factor)=c("Present","Absent")
levels(data$bop42.factor)=c("Present","Absent")
levels(data$bop43.factor)=c("Present","Absent")
levels(data$bop44.factor)=c("Present","Absent")
levels(data$bop45.factor)=c("Present","Absent")
levels(data$bop46.factor)=c("Present","Absent")
levels(data$bop47.factor)=c("Present","Absent")
levels(data$bop48.factor)=c("Present","Absent")
levels(data$dental_referral.factor)=c("None","Non-urgent care","Urgent care","Immediate care")
levels(data$referral_center.factor)=c("Public","Private","Other","None")

levels(data$diagnosis___1.factor)=c("Unchecked","Checked")
levels(data$diagnosis___2.factor)=c("Unchecked","Checked")
levels(data$diagnosis___3.factor)=c("Unchecked","Checked")
levels(data$diagnosis___4.factor)=c("Unchecked","Checked")
levels(data$diagnosis___5.factor)=c("Unchecked","Checked")
levels(data$diagnosis___6.factor)=c("Unchecked","Checked")
levels(data$diagnosis___7.factor)=c("Unchecked","Checked")
levels(data$diagnosis___8.factor)=c("Unchecked","Checked")
levels(data$diagnosis___9.factor)=c("Unchecked","Checked")
levels(data$crp.factor)=c("< 5 mg/L","> 5 mg/L","5 mg/L","None recorded")

#############################################################
###################################################################
#############################################################

write.table(data, file = "data_clean_17.04.25.csv", 
            sep=",", quote = FALSE, col.names=TRUE, row.names=FALSE)


####### to use by all
#############################################################
###################################################################
#############################################################



