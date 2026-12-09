library(tidyverse)

## Input
path <- "C:/.../data/"
acts <- read_tsv(str_glue("{path}activities_selected.tsv")) |>
					   select(uniprot_name__long.x, chembl_id, molregno, action, standard_value) |>
					   rename(uniprot_name__long = uniprot_name__long.x) |>
					   mutate(molregno = as.integer(molregno)) |>
					   distinct()

## Process
# Probably it would be better to trim molfile in the prev script, M END varies like \r\n | \r\n\r\n
structs <- read_file(str_glue("{path}structs_SD.SDF")) |> as_tibble() |>
								 separate_longer_delim(value, delim = "\r\n\r\n$$$$") |>
								 separate_wider_delim(value, delim = "\r\n>  <parent_molregno>\r\n", names = c("molfile", "parent_molregno"), too_many = "merge", too_few = "align_start") |>
								 separate_wider_delim(parent_molregno, delim = "\r\n\r\n>  <molregnos>\r\n", names = c("parent_molregno", "molregno"), too_many = "merge", too_few = "align_start") |>
								 separate_wider_delim(molregno, delim = "\r\n\r\n>  <MNA_DESCRIPTORS>\r\n", names = c("molregno", "mna"), too_many = "merge", too_few = "align_start") |>
								 filter(!is.na(parent_molregno)) |>
								 separate_longer_delim(molregno, delim = ", ") |>
								 group_by(mna) |>
								 mutate(molregno = str_c(molregno, collapse = ", ")) |>
								 slice_head(n = 1) |>
								 ungroup()
structs_struct   <- structs |> select(molfile, parent_molregno)  |> distinct() |> mutate(parent_molregno = as.integer(parent_molregno))
structs_molregno <- structs |> select(parent_molregno, molregno) |>
											separate_longer_delim(molregno, delim = ", ") |>
											distinct() |>
											mutate(parent_molregno = as.integer(parent_molregno), molregno = as.integer(molregno))
acts_molr <- acts |> inner_join(structs_molregno, by = "molregno") |>
											group_by(parent_molregno, chembl_id, action) |>
											mutate(standard_value = mean(standard_value),
															molregno = str_c(molregno, collapse = ", ")) |>
											slice_head(n = 1) |>
											ungroup() |>
											filter(standard_value <= 1000) |>
											rowwise() |>
											mutate(activity_at_1  = if_else(standard_value <= 1000, str_c(uniprot_name__long, " (", chembl_id, ") ", action, collapse = ""),  str_c("!", uniprot_name__long, " (", chembl_id, ") ", action, collapse = "")),
														 activity_at_10 = if_else(standard_value <= 10000, str_c(uniprot_name__long, " (", chembl_id, ") ", action, collapse = ""), str_c("!", uniprot_name__long, " (", chembl_id, ") ", action, collapse = ""))
											) |>
											ungroup() |>
											select(parent_molregno, molregno, standard_value, activity_at_1, activity_at_10) |>
											group_by(parent_molregno) |>
											mutate( standard_value = str_c(standard_value, collapse = "\r\n"),
														 activity_at_1  = str_c(activity_at_1, collapse = "\r\n"),
														 activity_at_10 = str_c(activity_at_10, collapse = "\r\n")
											) |>
											slice_head(n = 1) |>
											ungroup()
structs_acts  <- structs_struct |> inner_join(acts_molr, by = "parent_molregno") |>
										 distinct() |>
										 mutate(molfile = str_trim(molfile, side = "right"),
										 		f_1 = "\r\n>  <compound_id>\r\n", f_2 = "\r\n\r\n>  <molregnos>\r\n",
										 		f_3 = "\r\n\r\n>  <activity_value_nM>\r\n", f_4 = "\r\n\r\n>  <activity_at_1_uM>\r\n",
										 		f_5 = "\r\n\r\n>  <activity_at_10_uM>\r\n", end_rec = "\r\n\r\n$$$$"
										 ) |>
										 select(molfile, f_1, parent_molregno, f_4, activity_at_1, f_3, standard_value,
										 				f_2, molregno, f_5, activity_at_10, end_rec) |>
										 unite(rec, molfile:end_rec, sep = "")

## Export training set
# One compound is lost due to the prev processing steps - to consider 
write_lines(structs_acts[[1]] |> str_replace("\r\n", ""), str_glue("{path}MOA_trainingSet_2assess-onlyActives_1.SDF"), sep = "\r\n")
