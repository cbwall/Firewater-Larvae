########################################################################
### This calculates the soluble protein from a 96 well plate in corals from the SpectraMax iD5
### 
### Created by Chris Wall
### modified from Dr.Maya Powell, Dr. Nyssa Silbiger, and Hollie Putnam scripts
###
### Edited on 02/17/2026
#########################################################################

# load packages
if (!require("pacman")) install.packages("pacman") # for rapid install if not in library

# use pacman to load all the packages you are missing!
pacman::p_load("here", "tidyverse", "broom", "dplyr", "readr", "ggpmisc", "cowplot")

############################### 
### The script is formatted to extract data and perform standard curve for multiple plates all from a single spec read-out .csv
### It uses R projects for directories: you should have a folder names "ProtSpec" in your project folder for data and output

####### read in the spec data
plates<-read.csv("data/ProtSpec/plate 1_2_samples_stds_prot.csv", skip=17)
plates<-plates[, -c(1:2, 15:21)]
plates[]<-lapply(plates, as.numeric)
colnames(plates)<- c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12")

# plate 1: make sure plate order is correct on input sheet
plate1<-plates[(1:8),]
row.names(plate1) = c("A","B","C","D","E","F","G","H")
plate1$rows<-as.character(row.names(plate1))

# plate 2
plate2<-plates[(13:20),] # 4 extra trash rows here and some at end too
row.names(plate2) = c("A","B","C","D","E","F","G","H")
plate2$rows<-as.character(row.names(plate2))

### read in sampleIDs, in long form. Should have "sample.ID" (standards or sample names), "run" number, alphanumeric well
sampleIDs<-read.csv("data/ProtSpec/prot_map_pyroLar.csv") #metadata for spec
sampleIDs<- sampleIDs %>%
  dplyr::mutate(sample.type = ifelse(str_detect(sample.ID, "Stand"), "std", "samples")) %>% 
  select(sample.ID, sample.type, run, well)

# separate runs
sampleIDs.pt1<- sampleIDs[(sampleIDs$run=="1"),]
sampleIDs.pt2<-sampleIDs[(sampleIDs$run=="2"),]

# make into long format data
protPlate1 <- plate1 %>%
  dplyr::select(rows,1:12) %>%
  pivot_longer(cols = -rows, values_to = "abs", names_to = "columns") %>%
  mutate(columns = str_pad(as.character(columns), width = 1), # if want a leading 0 then: width = 2, pad = "0"
                          plate="plate1", 
                          well = paste0(rows, columns)) %>%  #make "wells" with paste of row and column
  select(plate, well, abs)

protPlate2 <- plate2 %>%
  dplyr::select(rows,1:12) %>%
  pivot_longer(cols = -rows, values_to = "abs", names_to = "columns") %>%
  mutate(column = str_pad(as.character(columns), width = 1), # only add a 0 in front of 1-9
                          plate="plate2", 
                          well = paste0(rows, columns)) %>%  #make "wells" with paste of row and column
 select(plate, well, abs)

#####################################
## combine with sampleID
#####################################
protPlate1.IDs<-merge.data.frame(protPlate1, sampleIDs.pt1, by="well", all=TRUE)
protPlate2.IDs<-merge.data.frame(protPlate2, sampleIDs.pt2, by="well", all=TRUE)

AllData<-rbind(protPlate1.IDs, protPlate2.IDs) #combine
AllData<-na.omit(AllData) # remove NAs

# rearrane
AllData<- AllData %>% dplyr::select(sample.ID, sample.type, run, plate, well, abs)

#####################################
# now you have 2 cleaned plate outputs
#####################################


#####################################
# standard curve: we will fit via linear regression and polynomial
#####################################
standards <- tribble(
  ~std, ~BSA_ug.mL,
  "StandardA",        2000, 
  "StandardB",        1500,
  "StandardC",        1000,
  "StandardD",         750,
  "StandardE",         500,
  "StandardF",         250,
  "StandardG",         125,
  "StandardH",          25,
  "StandardI",           0
)
AllData<- AllData %>% filter(!sample.ID %in% "StandardE.double") # remove this error (was pipet 2x)

# standard for plate1
std_curve_p1 <- AllData %>%
  filter(run == "1", sample.type == "std") %>%
  select(run, well, sample.ID, abs) %>%
  rename(std = sample.ID) %>%
  group_by(std) %>%
  summarise(mean_abs = mean(abs)) %>%  # calculate mean of standard triplicates
  #mutate(mean_abs_cor = mean_abs - mean_abs[std == "StandardI"]) %>%   # subtract blank absorbance value from all
  left_join(standards)

# standard for plate2
std_curve_p2 <- AllData %>%
  filter(run == "2", sample.type == "std") %>%
  select(run, well, sample.ID, abs) %>%
  rename(std = sample.ID) %>%
  group_by(std) %>%
  summarise(mean_abs = mean(abs)) %>%  # calculate mean of standard triplicates
  #mutate(mean_abs_cor = mean_abs - mean_abs[std == "StandardI"]) %>%   # subtract blank absorbance value from all
  left_join(standards)

std.pooled<-rbind(std_curve_p1, std_curve_p2)

#####################################
# Fit model for standard curve and plot it
#####################################

######### try with linear fits ######### 
mod.lin <- lm(BSA_ug.mL ~ mean_abs, data = std.pooled)
summary(mod.lin)
fitted.lin <- mod.lin %>% broom::augment() #add columns to the original dataset such as predictions, residuals and cluster assignments

# extract slope and intercept of linear model
intercept.lin<-mod.lin$coefficients[1]
slope.lin<-mod.lin$coefficients[2]

std_linear_plot <- std.pooled %>%
  ggplot(aes(x = mean_abs, y = BSA_ug.mL)) +
  geom_point(color = "red", size = 3) +
  geom_line(data = fitted.p1, aes(x = mean_abs, y = .fitted)) +
  labs(title = "Standard curve plate-pooled")


################## ################## ################## 
######### try with 3rd order polynomial fits, advised since daga isn't wholly linear 
################## ################## ################## 
######### plate pooled
std_poly<-ggplot(data = std.pooled, aes(x = mean_abs, y = BSA_ug.mL)) +
  stat_poly_line(formula = y ~ poly(x, 3, raw = TRUE)) +
  stat_poly_eq(formula = y ~ poly(x, 3, raw = TRUE), use_label("eq", "R2")) +
  geom_point(color = "red", size = 3)

# Build the plot and extract the equation
std_poly_build <- ggplot_build(std_poly)
equation_label <- std_poly_build$data[[2]]$label
print(equation_label) # R2=0.98

# write or the equations, solve for y = protein (x = mean corrected absorbance)
# "x" will be your blank corrected absorbance
y.poly<- prot ~ -89.6 + 1120*(x) - 246*(x)^2 + 37.2*(x)^3 # 3rd order polynomial for pooled standards

#####################################
#### summarize data for samples
#####################################
#just have samples, average across replicates
AllData.samples<-AllData %>% 
  dplyr::select(run, sample.type, sample.ID, abs) %>%
  filter(grepl("samples", sample.type)) %>%  # only sample names
  group_by(run, sample.ID) %>% # group by sample IDs
  summarise(mean_abs = mean(abs)) %>% # get means by sample
  mutate(prot.ug.mL =  (-89.6 + 1120*(mean_abs) - 246*(mean_abs)^2 + 37.2*(mean_abs)^3))
  
# visually check that all points fall within the standard curve

#####  linear fit
std.data.linear = std_linear_plot + 
  geom_point(data = AllData.samples, pch = "X", cex = 5, alpha = 0.3,
             aes(x = mean_abs, y = (slope.lin*mean_abs - intercept.lin))) + #from linear fit
  labs(title = "Samples projected on standard curve")

std.data.poly = std_poly + 
  geom_point(data = AllData.samples,
             aes(x = mean_abs, y = prot.ug.mL), pch = "X", cex = 5, alpha = 0.3) +
    labs(title = "Samples projected on std polynomial")

plot_grid(std.data.linear, std.data.poly)
dev.print(pdf, "data/ProtSpec/Std.plots.pdf", width=9, height=5)
dev.off()

##### final dataframe
prot<-AllData.samples

### Export the data
write_csv(prot, "output/prot_summary.csv") # print the summary data

################ ################ ################ 
################ PAU!
################ ################ ################ 

