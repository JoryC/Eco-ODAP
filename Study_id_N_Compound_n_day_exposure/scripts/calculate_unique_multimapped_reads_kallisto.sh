#!/bin/bash

# Create a temporary file to store results
temp_file=$(mktemp)

echo -e "Sample\tPct_Unique_of_Total\tPct_Multi_of_Total\tN_Total.Mapped\tN_Unique.Reads\tN_Multi.Reads\tPct_Mapped_of_Total\tN_All.Reads" > "$temp_file"

# Process each ERR directory
for dir in ERR*; do
  if [ -d "$dir" ] && [ -f "$dir/run_info.json" ]; then

    # Prefer jq, fallback to grep+sed if needed
    if command -v jq &> /dev/null; then
      n_processed=$(jq -r '.n_processed // 0' "$dir/run_info.json")
      n_pseudoaligned=$(jq -r '.n_pseudoaligned // 0' "$dir/run_info.json")
      n_unique=$(jq -r '.n_unique // 0' "$dir/run_info.json")
      p_pseudoaligned=$(jq -r '.p_pseudoaligned // empty' "$dir/run_info.json")
      p_unique=$(jq -r '.p_unique // empty' "$dir/run_info.json")
    else
      n_processed=$(grep -o '"n_processed":[^,}]*' "$dir/run_info.json" | sed 's/"n_processed"://')
      n_pseudoaligned=$(grep -o '"n_pseudoaligned":[^,}]*' "$dir/run_info.json" | sed 's/"n_pseudoaligned"://')
      n_unique=$(grep -o '"n_unique":[^,}]*' "$dir/run_info.json" | sed 's/"n_unique"://')
      p_pseudoaligned=$(grep -o '"p_pseudoaligned":[^,}]*' "$dir/run_info.json" | sed 's/"p_pseudoaligned"://')
      p_unique=$(grep -o '"p_unique":[^,}]*' "$dir/run_info.json" | sed 's/"p_unique"://')
    fi

    # Set counts as NA if missing
    [ -z "$n_processed" ] && n_processed="NA"
    [ -z "$n_pseudoaligned" ] && n_pseudoaligned="NA"
    [ -z "$n_unique" ] && n_unique="NA"

    # Calculate multi-mapped reads
    if [[ "$n_pseudoaligned" =~ ^[0-9]+$ ]] && [[ "$n_unique" =~ ^[0-9]+$ ]]; then
      n_multi=$(( n_pseudoaligned - n_unique ))
    else
      n_multi="NA"
    fi

    # Percentages: Prefer Kallisto's values, else calculate if possible

    # Calculate p_unique if missing
    if [ -z "$p_unique" ] && [ "$n_unique" != "NA" ] && [ "$n_processed" != "NA" ] && [ "$n_processed" != "0" ]; then
      if [[ "$n_processed" =~ ^[0-9]+$ ]]; then
        p_unique=$(echo "scale=2; 100*$n_unique/$n_processed" | bc)
      fi
    fi

    # Calculate p_pseudoaligned if missing
    if [ -z "$p_pseudoaligned" ] && [ "$n_pseudoaligned" != "NA" ] && [ "$n_processed" != "NA" ] && [ "$n_processed" != "0" ]; then
      if [[ "$n_processed" =~ ^[0-9]+$ ]]; then
        p_pseudoaligned=$(echo "scale=2; 100*$n_pseudoaligned/$n_processed" | bc)
      fi
    fi

    [ -z "$p_unique" ] && p_unique="NA"
    [ -z "$p_pseudoaligned" ] && p_pseudoaligned="NA"

    # Multi-mapped percentage
    if [[ "$p_pseudoaligned" =~ ^[0-9.]+$ ]] && [[ "$p_unique" =~ ^[0-9.]+$ ]]; then
      p_multi=$(echo "scale=2; $p_pseudoaligned - $p_unique" | bc)
      if (( $(echo "$p_multi < 0" | bc -l) )); then
        p_multi="0.00"
      fi
    else
      p_multi="NA"
    fi

    # Output in required order
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$dir" \
      "${p_unique}" \
      "${p_multi}" \
      "${n_pseudoaligned}" \
      "${n_unique}" \
      "${n_multi}" \
      "${p_pseudoaligned}" \
      "${n_processed}" \
      >> "$temp_file"

  else
    echo "Warning: Missing required run_info.json for $dir" >&2
  fi
done

# Display the results in a nice table
column -t "$temp_file"

# Calculate summary statistics
echo -e "\nSummary Statistics:"
tail -n +2 "$temp_file" | awk '
  BEGIN {min_unique=101; max_unique=0; min_multi=101; max_multi=0; count=0} 
  {
    count++;
    if ($2+0 < min_unique) min_unique=$2+0;
    if ($2+0 > max_unique) max_unique=$2+0;
    if ($3+0 < min_multi) min_multi=$3+0;
    if ($3+0 > max_multi) max_multi=$3+0;
  } 
  END {
    if (count == 0) {
      print "No data found. Check if paths to run_info.json are correct.";
    } else {
      printf "Uniquely mapped reads: min=%.2f%%, max=%.2f%%\n", min_unique, max_unique;
      printf "Multi-mapped reads:    min=%.2f%%, max=%.2f%%\n", min_multi, max_multi;
    }
  }'

# Clean up
rm "$temp_file"