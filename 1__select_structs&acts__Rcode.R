library(tidyverse)
library(rlang)
library(patchwork)
library(RMariaDB)
library(DBI)

# ! From line 125 starts commented code, which should be executed with manual processing in mind 

## Convinience, SEE: https://stackoverflow.com/questions/5831794/opposite-of-in-exclude-rows-with-values-specified-in-a-vector
`%not_in%` <- Negate(`%in%`)

## Connect
mysql_password = '2026mypsql'
con <- dbConnect(
  drv = RMariaDB::MariaDB(),
  dbname = 'chembl_37',
  username = 'root',
  password = mysql_password,
  host = NULL, 
  port = 3306
)

## Input
path <- ".../data/"
data <- read_tsv(str_glue("{path}ht_task.tsv")) |>
					   select(-critical_action) |>
					   select(-`...11`) |>
					   separate_longer_delim(action, delim = "; ") |>
					   mutate(action = str_trim(action)) |>
					   distinct()


## Check what to search for in the assays
of_interest <- data |> select(action) |>
					   distinct() |>
					   pull(action) |>
					   unique() |>
					   sort()
of_interest
# So, the following pattern appear

# activator               -> [\\s^]activat*
# agonist                 -> [\\s^]agon*
# antagonist              -> antagon*
# induction               -> induc*
# inhibition              -> inhib*
# inverse agonist         -> inverse agon*
# ligand displacement     -> displac*
# superantagonist         -> superantagon*
# suppression			  -> suppr*|down*reg
# synthesis alteration    -> synth
patterns <- tibble(action   = c('activator', 'agonist', 'antagonist', 'induction', 'inhibition', 'inverse agonist', 'ligand displacement', 'superantagonist', 'supression', 'synthesis alteration'),
					pattern = c('(\\s|^)activat.*', '(\\s|^)agon.*', '(\\s|^)antagon.*', '(\\s|^)induc.*', '(\\s|^)inhib.*', '(\\s|^)inverse agon.*', '(\\s|^)displacement of.*', '(\\s|^)superantagon.*', '(\\s|^)suppr.*', '(\\s|^)synth.*'))
data <- right_join(data, patterns, by = "action")

## Select assays and activities, where targets of interest had been studied;
t_chemblids <- str_c("'", data |> pull(chembl_id) |> sort() |> unique() |> str_c(collapse = "', '"), "'", collapse = "")
activity__query <- dbSendQuery(con, str_glue('SELECT td.tid, td.chembl_id as target_id, td.pref_name as target_name,
											 	td.organism as target_organism, td.target_type, ay.assay_id, ay.description,
											 	act.activity_id, act.molregno, act.action_type, act.modality,
											 	act.standard_type, act.standard_relation, act.standard_value, act.pchembl_value,
											 	act.standard_units, act.activity_comment, act.data_validity_comment, act.potential_duplicate
						                     FROM target_dictionary td JOIN
						                     	assays ay JOIN
						                      	activities act
						                     WHERE td.chembl_id IN ({t_chemblids}) AND
						                      	ay.tid = td.tid AND
						                      	act.assay_id = ay.assay_id AND
						                      	ay.src_id != 7'))
# Execute the query
activity__result <- dbFetch(activity__query)
dbClearResult(activity__query)

## Some basic stats & filtering
rawsum_standard_type_  <- activity__result |> select(standard_type)  |> group_by(standard_type)  |> summarize(n = n()) |> arrange(desc(n))
rawsum_standard_units_ <- activity__result |> select(standard_units) |>group_by(standard_units)  |> summarize(n = n()) |> arrange(desc(n))
rawsum_dvc_            <- activity__result |> select(data_validity_comment) |>group_by(data_validity_comment)  |> summarize(n = n()) |> arrange(desc(n))
rawsum_acmnt_          <- activity__result |> select(activity_comment) |>group_by(activity_comment)  |> summarize(n = n()) |> arrange(desc(n))

activities             <- activity__result |>
						  filter(
						  	data_validity_comment %not_in% c('Outside typical range', 'Potential missing data', 'Potential transcription error', 'Potential author error') &
						  	standard_type  %in% c('IC50', 'Ki', 'EC50', 'Activity', 'Inhibition', 'AC50', 'FC', 'Kd') &
						  	standard_units %in% c('nM', 'uM', '%', NA) &
						  	!is.na(standard_relation) &
						  	!is.na(standard_value)
						  )

# Summarize the action types and modalities
action_type_summary <- activity__result |> group_by(action_type) |> summarize(n = n()) |> arrange(desc(n))
modality_summary    <- activity__result |> group_by(modality) |> summarize(n = n()) |> arrange(desc(n))
# So, predifined types of actions and modalities are not exactly aligned with the list of desired MOAs,
# so it is possible to check assay description for unlabeled activities

## Check unlabeled activities for more
activities_unlabeled <- activities |> filter(is.na(action_type)  & is.na(modality))
activities_labeled   <- inner_join(data, activities |> filter(!is.na(action_type) & !is.na(modality)), by = c("chembl_id" = "target_id"), relationship = "many-to-many")
# labeled subset is super small, ~50 activity records

## Select among unlabeled records for each target, not for efficiency (binding rows), but simple
# # find matches
activities_dlabeled <- inner_join(data, activities_unlabeled, by = c("chembl_id" = "target_id"), relationship = "many-to-many") |>
									rowwise() |>
									mutate(is_detected = if_else(str_detect(description, regex(pattern)), 1, 0)) |>
					 				ungroup() |>
					 				filter(is_detected == 1) |>
					 				mutate(description = str_to_lower(description))
# Summarize again to see what is going on
sum_standard_type_  <- activities_dlabeled |> select(standard_type)  |> group_by(standard_type)  |> summarize(n = n()) |> arrange(desc(n))
sum_standard_units_ <- activities_dlabeled |> select(standard_units) |> group_by(standard_units) |> summarize(n = n()) |> arrange(desc(n))
sum_standard_vals_  <- activities_dlabeled |> select(standard_value) |> group_by(standard_value) |> summarize(n = n()) |> arrange(desc(n))
# So, from these summaries it could be seen that number of records where activity was measured in "%" is really small, thus these records could be omited,
# since they differ for sure from those measured in nM, etc.
# also, number of records in uM is also small () -> omit 
# also, FC records without units are also super rare -> omit
# also, there are enough data to use only precise meassurements, "="
activities_selected <- activities_dlabeled |> filter(
												standard_units    == 'nM' &
												standard_relation == '='  &
												(standard_type == "IC50" | standard_type == "EC50" | standard_type == "Ki")
											  )
sum_standard_type_  <- activities_selected |> select(standard_type)  |> group_by(standard_type)  |> summarize(n = n()) |> arrange(desc(n))
sum_standard_units_ <- activities_selected |> select(standard_units) |> group_by(standard_units) |> summarize(n = n()) |> arrange(desc(n))
sum_standard_vals_  <- activities_selected |> select(standard_value) |> group_by(standard_value) |> summarize(n = n()) |> arrange(desc(n))
# Such a simplistic labeling is not 100% accurate for sure (intraction of the matches is not considered), thus, records will be exported to be checked and updated if needed manually given the modest number of records.

# ! important piece should run once after manual check up
#write_tsv(activities_selected |> select(uniprot_name__long, chembl_id, action, pattern, assay_id, description) |> distinct(),
#			str_glue("{path}assays_labeled.tsv"), quote = "all")
#isOK_labeling <- read_tsv(str_glue("{path}assays_labeled.tsv")) |> mutate(assay_id = as.integer(assay_id))
#activities_selected <- activities_selected |> inner_join(isOK_labeling, by =c("chembl_id", "action", "pattern", "assay_id")) |>
#							filter(isOK == 1)

## Export SDF and activities
# Query
molregnos     <- activities_selected |> pull(molregno) |> sort() |> unique() |> str_c(collapse = ", ")
struct__query <- dbSendQuery(con, str_glue('SELECT mh.molregno, mh.parent_molregno, cs.molfile
											FROM molecule_hierarchy mh JOIN
												compound_structures cs
											WHERE mh.parent_molregno = cs.molregno AND
												mh.molregno IN ({molregnos})'))
struct__result <- dbFetch(struct__query)
dbClearResult(struct__query)
dbDisconnect(con)
# Prepare SDF for export and descriptors' calculation
sdf_2_export <- struct__result |> group_by(parent_molregno) |>
					mutate(molregno = str_c(molregno, collapse = ", ")) |>
					slice_head(n = 1) |>
					ungroup() |>
					mutate(f_1 = "\r\n>  <parent_molregno>\r\n", f_2 = "\r\n\r\n>  <molregnos>\r\n", end_rec = "\r\n\r\n$$$$") |>
					select(molfile, f_1, parent_molregno, f_2, molregno, end_rec) |>
					mutate(molfile = str_replace_all(molfile, "\n", "\r\n")) |>
					unite(rec, molfile:end_rec, sep = "")
# Export
write_lines(sdf_2_export[[1]], str_glue("{path}structs.SDF"), sep = "\r\n")
write_tsv(activities_selected |> distinct(),
			str_glue("{path}activities_selected.tsv"), quote = "all")
