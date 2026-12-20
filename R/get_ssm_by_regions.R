#' @title Get SSM By Regions.
#'
#' @description Efficiently retrieve all mutations across a range of genomic regions.
#'
#' @details This function internally calls get_ssm_by_region to retrieve SSM calls for the specified regions.
#'
#' @param these_samples_metadata Optional, a metadata table (with sample IDs in a column) to subset the return to.
#' @param regions_list A vector of regions in the chr:start-end format to restrict the returned SSM calls to.
#' @param regions_bed A data frame in BED format (a bed_data object or a plain data frame, with columns chrom, start and end, or those as its first three columns) with the coordinates you want to retrieve (recommended).
#' This parameter can also accept an additional column with region names that will be added to the return if `use_name_column = TRUE`
#' @param maf_data Use an already loaded MAF object of class "genomic_data" or "maf_data".
#' @param this_seq_type The seq_type you want back (one per call), default is genome. Samples of other seq_types in
#' `these_samples_metadata` are dropped, with a message when the default was used. This is deliberate: exomes cover
#' non-coding sequence only partly, so genome and exome calls for a region are combined only on purpose (call once per
#' seq_type and bind the results). Note that GAMBLR.results' `get_ssm_by_regions()` differs: it takes the seq_types from
#' `these_samples_metadata` and returns genome and exome calls together. Ignored when `maf_data` is provided.
#' @param streamlined If set to TRUE (default) only 3 columns will be kept in the returned data frame (start, sample_id and region_name).
#' @param projection Obtain variants projected to this reference (one of grch37 or hg38), default is grch37.
#' @param use_name_column If your bed-format data frame has a name column (must be named "name") these can be used to name your regions.
#' @param tool_name Optionally specify which tool to report variant from. The default is slms-3, also supports "publication" to
#'  return the exact variants as reported in the original papers. NOTE: this parameter is ignored when `maf_data` is provided.
#' @param verbose Set to TRUE to maximize the output to console. Default is FALSE.
#' This parameter also dictates the verbosity of any helper function internally called inside the main function.
#' @param ... Any additional parameters.
#'
#' @return Returns a data frame of variants in MAF-like format.
#'
#' @import tibble dplyr tidyr
#'
#' @export
#'
#' @examples
#' # Create bed data by adding custom names from the bundled ashm data frame
#' regions_bed = create_bed_data( GAMBLR.data::grch37_ashm_regions,
#'                           fix_names = "concat",
#'                           concat_cols = c("gene","region"),
#'                           sep="-")
#'
#' my_meta = get_gambl_metadata()
#'
#' # Get a full MAF-format data frame for all aSHM regions on grch37 coordinates
#' ashm_maf = get_ssm_by_regions(regions_bed = regions_bed,
#'                               these_samples_metadata = my_meta,
#'                               streamlined = FALSE)
#'
#' # Using a vector of regions in the chr:start-end format
#' one_region_maf = get_ssm_by_regions(regions_list = "chr2:136875000-136875097",
#'                          streamlined = FALSE,
#'                          projection = "grch37",
#'                          these_samples_metadata = my_meta)
#'
#' # Providing an existing MAF-format data frame from a tsv
#' \dontrun{
#'  maf_df = read_tsv("existing_grch37_data.tsv")
#'  maf = GAMBLR.utils::create_maf_data(maf_df, "grch37")
#'
#' maf_in_aSHM = get_ssm_by_regions(regions_bed = regions_bed,
#'                               streamlined = FALSE,
#'                               maf_data = maf)
#' }
#'
#' \dontrun{
#' # This example fails, as it should
#' #ashm_maf = get_ssm_by_regions(regions_bed = regions_bed,
#' #                              these_samples_metadata = my_meta,
#' #                               projection="hg38")
#' # Error in get_ssm_by_regions(regions_bed = regions_bed, these_samples_metadata = my_meta,  :
#' # requested projection: hg38 and genome_build of regions_bed: grch37 don't match
#' }
get_ssm_by_regions <- function(these_samples_metadata,
                               regions_list,
                               regions_bed,
                               maf_data,
                               this_seq_type = "genome",
                               streamlined = TRUE,
                               projection = "grch37",
                               use_name_column = FALSE,
                               tool_name = "slms-3",
                               verbose = FALSE,
                               ...) {

  # check provided projection
  # first, get valid projections
  valid_projections = c("grch37", "hg38")
  if (!projection %in% valid_projections) {
    stop("Please provide a valid projection. The following are available: ",
         paste(valid_projections, collapse = ", "), ".")
  }

  # check if any invalid parameters are provided
  check_excess_params(...)

  bed2region = function(x) {
    paste0(x[1], ":", as.numeric(x[2]), "-", as.numeric(x[3]))
  }

  if (missing(regions_list)) {
    if (!missing(regions_bed)) {
      if("bed_data" %in% class(regions_bed)){
        #confirm the genome builds match
        if(is.null(get_genome_build(regions_bed))){
          stop("something is wrong with regions_bed. No genome_build found!")
        }
        if(!get_genome_build(regions_bed)==projection){
          stop(paste("requested projection:",projection,"and genome_build of regions_bed:", get_genome_build(regions_bed), "don't match"))
        }
      }
      regions = apply(regions_bed, 1, bed2region)
    } else {
      if(projection == "grch37"){
        regions_bed = create_bed_data(grch37_ashm_regions,
                      genome_build = projection,
                      fix_names="concat",
                      concat_cols = c("gene","region"),
                      sep="-")
      }else if(projection == "hg38"){
        regions_bed = create_bed_data(hg38_ashm_regions,
                                      genome_build = projection,
                                      fix_names="concat",
                                      concat_cols = c("gene","region"),
                                      sep="-")
      }
      message(paste("defaulting to aSHM regions for ", projection))
      regions = apply(regions_bed, 1, bed2region)
    }
  } else {
    if(projection == "grch37"){
      regions = gsub(",", "", gsub("chr", "", regions_list))
    }else{
      regions = gsub(",", "", regions_list)
    }
  }

  # Build the regions data frame (Chromosome / Start_Position / End_Position / region)
  # Any BED-like data frame works (bed_data or not): coordinates from the
  # chrom/start/end columns (or the first three), names from a "name" column
  if(!missing(regions_bed)){
    bed = as.data.frame(regions_bed)
    coord_cols = if(all(c("chrom", "start", "end") %in% colnames(bed))) c("chrom", "start", "end") else colnames(bed)[1:3]
    regions_df = data.frame(Chromosome = as.character(bed[[coord_cols[1]]]),
                            Start_Position = as.numeric(bed[[coord_cols[2]]]),
                            End_Position = as.numeric(bed[[coord_cols[3]]]),
                            stringsAsFactors = FALSE)
    if(projection == "grch37"){
      regions_df$Chromosome = gsub("chr", "", regions_df$Chromosome)
    }
    regions_df$region = paste0(regions_df$Chromosome, ":", regions_df$Start_Position, "-", regions_df$End_Position)
    if("name" %in% colnames(bed)){
      regions_df$bed_name = as.character(bed$name)
    }

  }else{
    regions_df <- as.data.frame(regions) %>%
      `names<-`("regions") %>%
      separate(
        regions,
        c("Chromosome", "Start_Position", "End_Position"),
        ":|-"
      ) %>%
      mutate(
        Start_Position = as.numeric(Start_Position),
        End_Position = as.numeric(End_Position),
        region = paste0(Chromosome, ":", Start_Position, "-", End_Position)
      )
  }

  if(!missing(maf_data)){
    # Warn/notify the user what version of this function they are using
    message("Using the supplied maf_data")

    # Confirm the genome build and projection match
    if(is.null(get_genome_build(maf_data))){
      stop("No genome_build found for maf_data! Is it a genomic_data or maf_data Object?")
    }
    if(!get_genome_build(maf_data)==projection){
      stop(paste("requested projection:",projection,"and genome_build of maf_data:",
            get_genome_build(maf_data), "don't match"))
    }
    sample_maf <- maf_data %>%
      dplyr::filter(Tumor_Sample_Barcode %in% these_samples_metadata$sample_id)
    # Remove any existing region_name or name columns from this maf being made by
    # a previous call to get_ssm_by_regions. Only annotations from the current
    # regions_bed / regions_list will remain
    if("region_name" %in% names(sample_maf)){
      sample_maf <- sample_maf %>%
        dplyr::select(-region_name)
    }
    if("name" %in% names(sample_maf)){
      sample_maf <- sample_maf %>%
        dplyr::select(-name)
    }
  } else{
    # Warn/notify the user what version of this function they are using
    if (!isTRUE(getOption("GAMBLR.open.shown_ssm_msg"))) {
      message("Using the bundled SSM calls (.maf) calls in GAMBLR.data...")
      options(GAMBLR.open.shown_ssm_msg = TRUE)
    }
    if (verbose) {
      print("Using the non-default engine for efficiency...")
    }

    # Resolve samples of interest (id_ease retired)
    if(!missing(these_samples_metadata) && !is.null(these_samples_metadata)){
      metadata = .keep_seq_type(these_samples_metadata, this_seq_type, defaulted = missing(this_seq_type))
    }else{
      metadata = get_gambl_metadata(seq_type_filter = this_seq_type)
    }

    # Pull only the mutations inside the requested regions from indexed SQL,
    # rather than the genome-wide MAF, then attribute each mutation to its region.
    # Widen by 1 bp so the (strict) SQL range is inclusive; cool_overlaps refines.
    # get_ssm_from_db() already returns a deduplicated result (maf and ashm
    # were merged into one table with one write-time dedup pass), so no
    # post-hoc distinct() is needed here anymore.
    sample_maf <- GAMBLR.data::get_ssm_from_db(
      projection = projection,
      sample_ids = metadata$sample_id,
      tool_name = tool_name,
      regions = dplyr::transmute(regions_df,
                                 chrom = as.character(Chromosome),
                                 start = as.numeric(Start_Position) - 1,
                                 end   = as.numeric(End_Position) + 1)
    ) %>%
      create_maf_data(projection) %>%
      mutate(maf_seq_type = this_seq_type)
  }


    maf_df <- cool_overlaps(
      sample_maf,
      regions_df
    ) %>%
      dplyr::rename_with(~ gsub(".x", "", .x, fixed = TRUE)) %>%
      dplyr::select(all_of(c(names(sample_maf), "region")), any_of("bed_name"))

    if(use_name_column){
      if(!"bed_name" %in% colnames(regions_df)){
        stop("use_name_column = TRUE needs regions_bed with a column named \"name\"")
      }
      maf_df = maf_df %>%
        dplyr::mutate(region = bed_name) %>%
        dplyr::select(-bed_name)
    }else{
      maf_df = maf_df %>%
        dplyr::select(-dplyr::any_of("bed_name"))
    }
    maf_df = dplyr::rename(maf_df,c("region_name"="region"))

    # To remove duplicate rows in the case of the same region provided more than once
    maf_df <- unique(maf_df)

    if(streamlined){

      maf_df = dplyr::select(maf_df,Start_Position,Tumor_Sample_Barcode,region_name) %>%
        dplyr::rename(c("sample_id"="Tumor_Sample_Barcode","start"="Start_Position"))

    }
    return(maf_df)


}
