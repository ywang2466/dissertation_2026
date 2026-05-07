anchor_100 <- read.csv("data/human_identified_anchor_networks.csv")
anchor_85 <- head(anchor_100, 85)
mm_df <- read.csv("data/multimodal_dataset.csv")

# Select lines with the unique_id of 100 anchors 
parameter_range_df <- mm_df %>% filter(mm_df$unique_index %in% anchor_100$Unique_id)
max(parameter_range_df[parameter_range_df$modality == "eye",]$Start) # eye_max = 648.619
max(parameter_range_df[parameter_range_df$modality == "log",]$Start) # log_max = 679.871

