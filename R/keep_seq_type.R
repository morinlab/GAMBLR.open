# Restrict metadata to the requested seq_type(s) for the region accessors. When the caller relied on the default
# (genome) rather than naming a seq_type, say how many samples of other seq_types were dropped: genome and exome
# calls aren't mixed silently, but the drop shouldn't be silent either.
.keep_seq_type = function(metadata, this_seq_type, defaulted){
  keep = metadata$seq_type %in% this_seq_type
  if(defaulted && any(!keep)){
    n = table(metadata$seq_type[!keep])
    message(sprintf("Returning %s calls only: %s dropped from these_samples_metadata. Pass this_seq_type = \"<type>\" ",
                    paste(this_seq_type, collapse = "/"),
                    paste(sprintf("%d %s sample%s", as.integer(n), names(n), ifelse(n == 1, "", "s")), collapse = ", ")),
            "for their calls (one seq_type per call, so genome and exome calls are combined only on purpose).")
  }
  metadata[keep, , drop = FALSE]
}
