# Historical two-sheet chained-equation workflow and consolidated workbook export.
# The main analysis reads the separate locked MIDS bundle.
# Codes and factor order follow the archived input. Unreported IPAQ remains a separate level.

M <- 10

MAXIT <- 10

SEED <- ukb_seed

impute_vars <- c("Sex", "Sleep.duration", "Alcohol.drinker.status", "Ethnic.background", "BMI", "Age.at.recruitment", 
    "Townsend.deprivation.index", "Education", "Healthy.Diet.Score")

zero_fill_non_imputed_vars <- c("pack.year")

binary_vars <- c("Sex", "Ethnic.background", "Education")

multicategory_vars <- c("Alcohol.drinker.status")

numeric_vars <- c("Sleep.duration", "BMI", "Age.at.recruitment", "Townsend.deprivation.index", "Healthy.Diet.Score")

auxiliary_numeric_vars <- c("pack.year", "MASLD.T", "PRS", "phenoage_accel")

categorical_impute_vars <- c(binary_vars, multicategory_vars)

factor_levels <- list(Sex = c("1", "2"), Alcohol.drinker.status = c("1", "2", "3"), Ethnic.background = c("0", 
    "1"), IPAQ.activity.group = c("1", "2", "3", "4"), Education = c("0", "1"), TWFC = c("0", "1", 
    "2", "3"), MASLD = c("0", "1"), PRS.Median = c("1", "2"))

missing_text_values <- c("", "na", "n/a", "nan", "null", "missing", "unknown", "do not know", "don't know", 
    "prefer not to answer", "prefer not to say", "refused", "not available", "not applicable")

clean_missing_text <- function(x) {
    x_character <- trimws(as.character(x))
    x_lower <- tolower(x_character)
    missing_position <- (is.na(x) | x_lower %in% missing_text_values)
    x_character[missing_position] <- NA_character_
    return(x_character)
}

convert_numeric_checked <- function(x, variable_name, sheet_name) {
    cleaned <- clean_missing_text(x)
    numeric_value <- suppressWarnings(as.numeric(cleaned))
    invalid_position <- (!is.na(cleaned) & is.na(numeric_value))
    if (any(invalid_position)) {
        invalid_values <- unique(cleaned[invalid_position])
        stop(paste0(sheet_name, " variable ", variable_name, " contains values that cannot be converted to numbers: ", 
            paste(head(invalid_values, 20), collapse = ", ")))
    }
    converted_to_missing <- (!is.na(x) & is.na(numeric_value))
    if (any(converted_to_missing)) {
        converted_values <- unique(trimws(as.character(x[converted_to_missing])))
        message(sheet_name, " variable ", variable_name, " has ", sum(converted_to_missing), " special responses converted to NA: ", 
            paste(head(converted_values, 10), collapse = ", "))
    }
    return(numeric_value)
}

convert_factor_checked <- function(x, variable_name, allowed_levels, sheet_name) {
    cleaned <- clean_missing_text(x)
    cleaned <- sub(pattern = "\\.0+$", replacement = "", x = cleaned)
    cleaned_lower <- tolower(cleaned)
    if (variable_name == "Sex") {
        cleaned[cleaned_lower == "male"] <- "1"
        cleaned[cleaned_lower == "female"] <- "2"
    }
    if (variable_name == "Alcohol.drinker.status") {
        cleaned[cleaned_lower == "never"] <- "1"
        cleaned[cleaned_lower %in% c("previous", "former")] <- "2"
        cleaned[cleaned_lower == "current"] <- "3"
    }
    if (variable_name == "Ethnic.background") {
        cleaned[cleaned_lower == "white"] <- "0"
        cleaned[cleaned_lower %in% c("non-white", "non white", "nonwhite")] <- "1"
    }
    if (variable_name == "IPAQ.activity.group") {
        cleaned[cleaned_lower == "low"] <- "1"
        cleaned[cleaned_lower == "moderate"] <- "2"
        cleaned[cleaned_lower == "high"] <- "3"
        cleaned[cleaned_lower %in% c("not reported", "not_reported")] <- "4"
    }
    if (variable_name == "Education") {
        cleaned[cleaned_lower %in% c("college or above", "college_or_above")] <- "0"
        cleaned[cleaned_lower %in% c("below college", "below_college")] <- "1"
    }
    invalid_values <- setdiff(unique(cleaned[!is.na(cleaned)]), allowed_levels)
    if (length(invalid_values) > 0) {
        stop(paste0(sheet_name, " variable ", variable_name, " has unexpected codes: ", paste(invalid_values, 
            collapse = ", "), ". Allowed codes: ", paste(allowed_levels, collapse = ", ")))
    }
    factor(cleaned, levels = allowed_levels)
}

find_sheet_case_insensitive <- function(actual_sheet_names, target_name) {
    actual_clean <- tolower(trimws(actual_sheet_names))
    target_clean <- tolower(trimws(target_name))
    matched_position <- which(actual_clean == target_clean)
    if (length(matched_position) == 0) {
        stop(paste0("Worksheet not found: ", target_name, ". Available worksheets: ", paste(actual_sheet_names, 
            collapse = ", ")))
    }
    if (length(matched_position) > 1) {
        stop(paste0("Multiple worksheets match ", target_name, "."))
    }
    return(actual_sheet_names[matched_position])
}

check_input_data <- function(data, sheet_name) {
    if (anyDuplicated(names(data)) > 0) {
        duplicated_names <- unique(names(data)[duplicated(names(data))])
        stop(paste0(sheet_name, " has duplicate column names: ", paste(duplicated_names, collapse = ", ")))
    }
    required_variables <- unique(c("eid", impute_vars, zero_fill_non_imputed_vars, "IPAQ.activity.group"))
    missing_variables <- setdiff(required_variables, names(data))
    if (length(missing_variables) > 0) {
        stop(paste0(sheet_name, " is missing required variables: ", paste(missing_variables, collapse = ", ")))
    }
    if (any(is.na(data$eid))) {
        stop(paste0(sheet_name, " has missing eid values."))
    }
    duplicated_eid_number <- sum(duplicated(data$eid))
    if (duplicated_eid_number > 0) {
        warning(paste0(sheet_name, " contains ", duplicated_eid_number, " duplicate eid values. ", "Rows are retained and imputed individually."))
    }
    message(sheet_name, ": read ", nrow(data), " rows and ", ncol(data), " columns.")
}

prepare_mice_data <- function(original_data, sheet_name) {
    output_base <- original_data
    original_ipaq <- original_data$IPAQ.activity.group
    model_data <- original_data[, setdiff(names(original_data), "eid"), drop = FALSE]
    for (variable_name in intersect(names(factor_levels), names(model_data))) {
        converted_factor <- convert_factor_checked(x = model_data[[variable_name]], variable_name = variable_name, 
            allowed_levels = factor_levels[[variable_name]], sheet_name = sheet_name)
        model_data[[variable_name]] <- converted_factor
        if (variable_name %in% impute_vars) {
            output_base[[variable_name]] <- suppressWarnings(as.integer(as.character(converted_factor)))
        }
    }
    variables_to_numeric <- intersect(unique(c(numeric_vars, auxiliary_numeric_vars)), names(model_data))
    for (variable_name in variables_to_numeric) {
        converted_numeric <- convert_numeric_checked(x = model_data[[variable_name]], variable_name = variable_name, 
            sheet_name = sheet_name)
        model_data[[variable_name]] <- converted_numeric
        if (variable_name %in% impute_vars) {
            output_base[[variable_name]] <- converted_numeric
        }
    }
    pack_missing_before_zero <- sum(is.na(model_data[["pack.year"]]))
    if (pack_missing_before_zero > 0) {
        model_data[["pack.year"]][is.na(model_data[["pack.year"]])] <- 0
        message(sheet_name, ": pack.year kept as observed with ", pack_missing_before_zero, " missing values set to zero.")
    }
    else {
        message(sheet_name, ": pack.year has no missing values.")
    }
    output_base[["pack.year"]] <- as.numeric(model_data[["pack.year"]])
    if (any(is.na(model_data[["pack.year"]]))) {
        stop(paste0(sheet_name, " still has missing pack.year after zero replacement."))
    }
    remaining_character_vars <- names(model_data)[vapply(model_data, is.character, logical(1))]
    for (variable_name in remaining_character_vars) {
        cleaned <- clean_missing_text(model_data[[variable_name]])
        model_data[[variable_name]] <- factor(cleaned)
    }
    observed_sleep <- model_data$Sleep.duration[!is.na(model_data$Sleep.duration)]
    non_integer_sleep <- abs(observed_sleep - round(observed_sleep)) > 1e-08
    if (any(non_integer_sleep)) {
        invalid_sleep_values <- unique(observed_sleep[non_integer_sleep])
        stop(paste0(sheet_name, " has non-integer Sleep.duration values: ", paste(head(invalid_sleep_values, 
            20), collapse = ", ")))
    }
    model_data$Sleep.duration <- as.numeric(round(model_data$Sleep.duration))
    output_base$Sleep.duration <- ifelse(is.na(output_base$Sleep.duration), NA_integer_, as.integer(round(output_base$Sleep.duration)))
    ipaq_clean <- model_data$IPAQ.activity.group
    message(sheet_name, ": IPAQ code 1 count = ", sum(ipaq_clean == "1", na.rm = TRUE))
    message(sheet_name, ": IPAQ code 2 count = ", sum(ipaq_clean == "2", na.rm = TRUE))
    message(sheet_name, ": IPAQ code 3 count = ", sum(ipaq_clean == "3", na.rm = TRUE))
    message(sheet_name, ": IPAQ code 4 count = ", sum(ipaq_clean == "4", na.rm = TRUE))
    message(sheet_name, ": missing IPAQ count = ", sum(is.na(ipaq_clean)), "; these values are not imputed.")
    return(list(model_data = model_data, output_base = output_base, original_ipaq = original_ipaq, 
        pack_missing_before_zero = pack_missing_before_zero))
}

build_mice_specification <- function(model_data, sheet_name, pack_missing_before_zero) {
    method <- setNames(rep("", ncol(model_data)), names(model_data))
    missing_counts <- colSums(is.na(model_data))
    for (variable_name in intersect(numeric_vars, names(model_data))) {
        if (missing_counts[variable_name] > 0) {
            method[variable_name] <- "pmm"
        }
    }
    for (variable_name in intersect(binary_vars, names(model_data))) {
        if (missing_counts[variable_name] > 0) {
            method[variable_name] <- "logreg"
        }
    }
    for (variable_name in intersect(multicategory_vars, names(model_data))) {
        if (missing_counts[variable_name] > 0) {
            method[variable_name] <- "polyreg"
        }
    }
    if ("IPAQ.activity.group" %in% names(method)) {
        method["IPAQ.activity.group"] <- ""
    }
    if ("pack.year" %in% names(method)) {
        method["pack.year"] <- ""
    }
    active_targets <- names(method)[method != ""]
    if (length(active_targets) == 0) {
        stop(paste0(sheet_name, " has no missing values in the imputation targets."))
    }
    for (variable_name in active_targets) {
        observed_values <- model_data[[variable_name]][!is.na(model_data[[variable_name]])]
        if (length(observed_values) == 0) {
            stop(paste0(sheet_name, " variable ", variable_name, " is entirely missing and cannot be imputed by the specified model."))
        }
        unique_number <- length(unique(as.character(observed_values)))
        if (variable_name %in% categorical_impute_vars && unique_number < 2) {
            stop(paste0(sheet_name, " categorical variable ", variable_name, " has fewer than two observed categories. ", 
                "Regression imputation requires at least two categories."))
        }
    }
    predictor_matrix <- matrix(0, nrow = ncol(model_data), ncol = ncol(model_data), dimnames = list(names(model_data), 
        names(model_data)))
    has_variation <- vapply(model_data, function(x) {
        observed <- x[!is.na(x)]
        length(observed) > 0 && length(unique(as.character(observed))) > 1
    }, logical(1))
    usable_predictors <- names(model_data)[has_variation]
    incomplete_non_imputed <- setdiff(names(model_data)[colSums(is.na(model_data)) > 0], active_targets)
    if (length(incomplete_non_imputed) > 0) {
        message(sheet_name, ": variables with missing values and no imputation model ", "are excluded from the predictor matrix: ", 
            paste(incomplete_non_imputed, collapse = ", "))
    }
    usable_predictors <- setdiff(usable_predictors, incomplete_non_imputed)
    for (target_variable in active_targets) {
        predictors_for_target <- setdiff(usable_predictors, target_variable)
        predictor_matrix[target_variable, predictors_for_target] <- 1
    }
    diag(predictor_matrix) <- 0
    predictor_matrix["IPAQ.activity.group", ] <- 0
    if (any(is.na(model_data$IPAQ.activity.group))) {
        predictor_matrix[, "IPAQ.activity.group"] <- 0
        message(sheet_name, ": IPAQ is incomplete and is not imputed. ", "It is excluded from the predictor matrix.")
    }
    else {
        message(sheet_name, ": complete IPAQ is available as an auxiliary predictor.")
    }
    predictor_numbers <- rowSums(predictor_matrix)
    no_predictor_targets <- active_targets[predictor_numbers[active_targets] == 0]
    if (length(no_predictor_targets) > 0) {
        stop(paste0(sheet_name, " has imputation targets without predictors: ", paste(no_predictor_targets, 
            collapse = ", ")))
    }
    information_variables <- unique(c(impute_vars, "IPAQ.activity.group", "pack.year"))
    reported_missing_before <- as.integer(missing_counts[information_variables])
    reported_missing_before[information_variables == "pack.year"] <- as.integer(pack_missing_before_zero)
    method_information <- data.frame(Sheet = sheet_name, Variable = information_variables, Missing_before = reported_missing_before, 
        Method = unname(method[information_variables]), Predictor_number = as.integer(predictor_numbers[information_variables]), 
        stringsAsFactors = FALSE)
    method_information$Method[method_information$Variable == "IPAQ.activity.group"] <- "Not imputed; original missing retained"
    method_information$Method[method_information$Variable == "pack.year"] <- "Not imputed; missing replaced with 0"
    method_information$Method[method_information$Method == ""] <- "No missing, not imputed"
    return(list(method = method, predictor_matrix = predictor_matrix, active_targets = active_targets, 
        method_information = method_information))
}

check_logged_events <- function(mids_object, sheet_name) {
    events <- mids_object$loggedEvents
    if (is.null(events) || nrow(events) == 0) {
        message(sheet_name, ": no imputation events logged.")
    }
    else {
        warning(paste0(sheet_name, " logged events during imputation. ", "See the console output."))
        print(events)
    }
}

extract_completed_dataset <- function(mids_object, prepared_object, imputation_number, sheet_name) {
    completed_model <- complete(mids_object, action = imputation_number)
    completed_output <- prepared_object$output_base
    for (variable_name in impute_vars) {
        completed_value <- completed_model[[variable_name]]
        if (variable_name %in% categorical_impute_vars) {
            completed_value <- suppressWarnings(as.integer(as.character(completed_value)))
        }
        else {
            completed_value <- suppressWarnings(as.numeric(as.character(completed_value)))
        }
        if (variable_name == "Sleep.duration") {
            completed_value <- as.integer(round(completed_value))
        }
        completed_output[[variable_name]] <- completed_value
    }
    variables_required_complete <- unique(c(impute_vars, "pack.year"))
    remaining_missing <- colSums(is.na(completed_output[, variables_required_complete, drop = FALSE]))
    if (any(remaining_missing > 0)) {
        problematic_variables <- names(remaining_missing)[remaining_missing > 0]
        stop(paste0(sheet_name, " draw ", imputation_number, " still has missing values: ", 
            paste(paste0(problematic_variables, "=", remaining_missing[problematic_variables]), collapse = "; ")))
    }
    if (any(abs(completed_output$Sleep.duration - round(completed_output$Sleep.duration)) > 1e-08, 
        na.rm = TRUE)) {
        stop(paste0(sheet_name, " draw ", imputation_number, " has non-integer Sleep.duration values."))
    }
    ipaq_unchanged <- identical(as.character(completed_output$IPAQ.activity.group), as.character(prepared_object$original_ipaq))
    if (!ipaq_unchanged) {
        stop(paste0(sheet_name, " draw ", imputation_number, " changed IPAQ values."))
    }
    if (any(is.na(completed_output[["pack.year"]])) || !identical(as.numeric(completed_output[["pack.year"]]), 
        as.numeric(prepared_object$output_base[["pack.year"]]))) {
        stop(paste0(sheet_name, " draw ", imputation_number, " changed pack.year values or contains missing pack.year."))
    }
    for (variable_name in impute_vars) {
        original_values <- prepared_object$output_base[[variable_name]]
        completed_values <- completed_output[[variable_name]]
        observed_position <- !is.na(original_values)
        original_observed <- as.character(original_values[observed_position])
        completed_observed <- as.character(completed_values[observed_position])
        if (!identical(original_observed, completed_observed)) {
            stop(paste0(sheet_name, " draw ", imputation_number, " variable ", variable_name, 
                " changed observed values."))
        }
    }
    if (nrow(completed_output) != nrow(prepared_object$output_base)) {
        stop(paste0(sheet_name, " draw ", imputation_number, " changed the row count."))
    }
    if (!identical(as.character(completed_output$eid), as.character(prepared_object$output_base$eid))) {
        stop(paste0(sheet_name, " draw ", imputation_number, " changed eid values or row order."))
    }
    if (!identical(names(completed_output), names(prepared_object$output_base))) {
        stop(paste0(sheet_name, " draw ", imputation_number, " changed column names or column order."))
    }
    return(completed_output)
}

row_mode <- function(x) {
    observed <- x[!is.na(x)]
    if (length(observed) == 0) {
        return(NA_character_)
    }
    frequency <- table(observed)
    maximum_frequency <- max(frequency)
    tied_values <- names(frequency)[frequency == maximum_frequency]
    numeric_tied <- suppressWarnings(as.numeric(tied_values))
    if (all(is.finite(numeric_tied))) {
        return(as.character(min(numeric_tied)))
    }
    sort(tied_values)[1]
}

make_single_summary_dataset <- function(mids_object, prepared_object, sheet_name) {
    completed_list <- vector(mode = "list", length = M)
    for (imputation_number in seq_len(M)) {
        message(sheet_name, ": reading draw ", imputation_number, "/", M, " for the consolidated export.")
        completed_list[[imputation_number]] <- extract_completed_dataset(mids_object = mids_object, 
            prepared_object = prepared_object, imputation_number = imputation_number, sheet_name = sheet_name)
    }
    summary_data <- prepared_object$output_base
    for (variable_name in impute_vars) {
        original_value <- prepared_object$output_base[[variable_name]]
        missing_position <- is.na(original_value)
        if (!any(missing_position)) {
            next
        }
        if (variable_name %in% categorical_impute_vars) {
            imputed_matrix <- do.call(cbind, lapply(completed_list, function(current_data) {
                as.character(current_data[[variable_name]])
            }))
            pooled_value <- apply(imputed_matrix, 1, row_mode)
            pooled_value <- suppressWarnings(as.integer(pooled_value))
        }
        else {
            imputed_matrix <- do.call(cbind, lapply(completed_list, function(current_data) {
                suppressWarnings(as.numeric(current_data[[variable_name]]))
            }))
            pooled_value <- rowMeans(imputed_matrix, na.rm = TRUE)
            pooled_value[is.nan(pooled_value)] <- NA_real_
            if (variable_name == "Sleep.duration") {
                pooled_value <- as.integer(round(pooled_value))
            }
        }
        summary_data[[variable_name]][missing_position] <- pooled_value[missing_position]
    }
    summary_data[["pack.year"]] <- as.numeric(prepared_object$output_base[["pack.year"]])
    summary_data[["IPAQ.activity.group"]] <- prepared_object$original_ipaq
    required_complete <- unique(c(impute_vars, "pack.year"))
    remaining_missing <- colSums(is.na(summary_data[, required_complete, drop = FALSE]))
    if (any(remaining_missing > 0)) {
        problematic <- names(remaining_missing)[remaining_missing > 0]
        stop(paste0(sheet_name, " consolidated export still has missing values: ", paste(paste0(problematic, 
            "=", remaining_missing[problematic]), collapse = "; ")))
    }
    for (variable_name in impute_vars) {
        original_value <- prepared_object$output_base[[variable_name]]
        observed_position <- !is.na(original_value)
        if (!identical(as.character(summary_data[[variable_name]][observed_position]), as.character(original_value[observed_position]))) {
            stop(paste0(sheet_name, " consolidated export variable ", variable_name, " changed observed values."))
        }
    }
    if (!identical(as.character(summary_data$eid), as.character(prepared_object$output_base$eid))) {
        stop(paste0(sheet_name, " consolidated export changed eid values or row order."))
    }
    if (!identical(as.character(summary_data$IPAQ.activity.group), as.character(prepared_object$original_ipaq))) {
        stop(paste0(sheet_name, " consolidated export changed IPAQ values."))
    }
    if (any(is.na(summary_data[["pack.year"]])) || !identical(as.numeric(summary_data[["pack.year"]]), 
        as.numeric(prepared_object$output_base[["pack.year"]]))) {
        stop(paste0(sheet_name, " consolidated export changed pack.year or contains missing pack.year."))
    }
    if (nrow(summary_data) != nrow(prepared_object$output_base)) {
        stop(paste0(sheet_name, " consolidated export has an unexpected row count."))
    }
    if (!identical(names(summary_data), names(prepared_object$output_base))) {
        stop(paste0(sheet_name, " consolidated export changed column names or order."))
    }
    rm(completed_list)
    gc(verbose = FALSE)
    summary_data
}

path <- input_files[["ukb_raw"]]

output <- file.path(output_root, "private", "Historical_MICE")

dir.create(output, recursive = TRUE, showWarnings = FALSE)

tabs <- c("Sheet1", "Sheet2")

prepared <- setNames(lapply(tabs, function(s) {
    name <- find_sheet_case_insensitive(readxl::excel_sheets(path), s)
    base <- as.data.frame(readxl::read_excel(path, sheet = name), check.names = FALSE)
    names(base) <- trimws(names(base))
    check_input_data(base, s)
    prepare_mice_data(base, s)
}), tabs)

spec <- lapply(tabs, function(s) {
    p <- prepared[[s]]
    build_mice_specification(p$model_data, s, p$pack_missing_before_zero)
})

set.seed(SEED)

draws <- setNames(lapply(seq_along(tabs), function(i) {
    s <- tabs[i]
    sp <- spec[[i]]
    object <- mice::mice(data = prepared[[s]]$model_data, m = M, maxit = MAXIT, method = sp$method, 
        predictorMatrix = sp$predictor_matrix, visitSequence = sp$active_targets, printFlag = TRUE)
    check_logged_events(object, s)
    object
}), tabs)

saveRDS(c(draws, list(random_seed = SEED, number_of_imputations = M, max_iterations = MAXIT)), file.path(output, 
    "UKB_historical_mids.rds"))

summary <- setNames(lapply(tabs, function(s) make_single_summary_dataset(draws[[s]], prepared[[s]], 
    s)), tabs)

openxlsx::write.xlsx(summary, file.path(output, "UKB_historical_summary.xlsx"), keepNA = TRUE, overwrite = TRUE)

