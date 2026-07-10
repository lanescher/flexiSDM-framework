## ---------------------------
## Objective:
##    - Isolate GPOR and DMAR records from the raw GBIF download and format
##      them for flexiSDM
##
## Input:
##    - data/gbif-raw.csv (raw GBIF download; see https://doi.org/10.15468/dl.yk3npj)
##
## Output:
##    - data/data-ready/GPOR_iNat_PO.csv, GPOR_museum_PO.csv
##    - data/data-ready/DMAR_iNat_PO.csv, DMAR_museum_PO.csv
##
## ---------------------------

# remotes::install_git('https://code.usgs.gov/eastern-ecological-science-center/nearmi/SpFut-processGBIF', force = T, ref = "1.0.1")

library(tidyverse)
library(SpFut.processGBIF)
library(rgbif)


# Download all of Amphibia ----
# Download the dataset from: https://doi.org/10.15468/dl.yk3npj
# Unzip, rename csv file "gbif-raw.csv", and move to data/


gbif <- read.delim("data/gbif-raw.csv",
                   sep = "\t", quote = "", na.strings = "")
dat <- list(dat = gbif,
            citation = NULL)


# Isolate GPOR and DMAR ----

sp <- c("Gyrinophilus porphyriticus", "Desmognathus marmoratus")
sp.codes <- c("GPOR", "DMAR")


for (s in 1:length(sp)) {
  dat1 <- dat$dat %>%
    filter(species == sp[s])
  dat1 <- clean_gbif(dat1)
  
  
  # Get iNat data and format for flexiSDM
  dat2 <- dat1 %>%
    
    filter(datasetKey == "50c9509d-22c7-4a22-a47d-8c48425ef4a7") %>% # this is more accurate than institutionCode == "iNaturalist"    
    
    dplyr::mutate(date = substr(eventDate, 1, 10),
                  date = lubridate::as_date(date),
                  year = lubridate::year(date),
                  lat = decimalLatitude,
                  lon = decimalLongitude,
                  coord.unc = coordinateUncertaintyInMeters,
                  survey.conducted = 1,
                  count = 1,
                  data.type = "PO",
                  age = "NR",
                  individual.id = NA,
                  time.to.detect = NA,
                  species = sp.codes[s]) %>%
    
    # make site.id
    dplyr::group_by(lat, lon) %>%
    dplyr::mutate(site.id = paste0(source, dplyr::cur_group_id())) %>%
    dplyr::ungroup() %>%
    
    
    # get survey.id
    dplyr::mutate(survey.id = 1:nrow(.),
                  pass.id = 1,
                  survey.pass = paste0(survey.id, "_", pass.id)) %>%
    
    
    # select cols to keep
    dplyr::select(site.id, lat, lon, stateProvince, source, coord.unc, eventDate,
                  day, month, year, survey.conducted, survey.id, pass.id,
                  survey.pass, data.type, species, age, individual.id,
                  time.to.detect, count)
  
  write.csv(dat2, paste0("data/data-ready/", sp.codes[s], "_iNat_PO.csv"))
  
  
  # Get museum data and format for flexiSDM
  dat3 <- dat1 %>%
    
    filter(basisOfRecord == "PRESERVED_SPECIMEN") %>%
    
    dplyr::mutate(date = substr(eventDate, 1, 10),
                  date = lubridate::as_date(date),
                  year = lubridate::year(date),
                  lat = decimalLatitude,
                  lon = decimalLongitude,
                  coord.unc = coordinateUncertaintyInMeters,
                  survey.conducted = 1,
                  count = 1,
                  data.type = "PO",
                  age = "NR",
                  individual.id = NA,
                  time.to.detect = NA,
                  species = sp.codes[s]) %>%
    
    # make site.id
    dplyr::group_by(lat, lon) %>%
    dplyr::mutate(site.id = paste0(source, dplyr::cur_group_id())) %>%
    dplyr::ungroup() %>%
    
    
    # get survey.id
    dplyr::mutate(survey.id = 1:nrow(.),
                  pass.id = 1,
                  survey.pass = paste0(survey.id, "_", pass.id)) %>%
    
    
    # select cols to keep
    dplyr::select(site.id, lat, lon, stateProvince, source, coord.unc, eventDate,
                  day, month, year, survey.conducted, survey.id, pass.id,
                  survey.pass, data.type, species, age, individual.id,
                  time.to.detect, count)
  
  write.csv(dat3, paste0("data/data-ready/", sp.codes[s], "_museum_PO.csv"))
  
  
}
