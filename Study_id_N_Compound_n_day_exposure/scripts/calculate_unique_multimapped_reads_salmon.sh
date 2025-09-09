#!/bin/bash

# Create a temporary file to store results
temp_file=$(mktemp)

echo -e "Sample\tPct_Unique_of_Total\tPct_Multi_of_Total\tN_Total.Mapped\tN_Unique.Reads\tN_Multi.Reads\tPct_Mapped_of_Total\tN_All.Reads" > "$temp_file"

# Process each ERR directory
for dir in ERR*; do
  if [ -d "$dir" ] && [ -f "$dir/aux_info/ambig_info.tsv" ] && [ -f "$dir/aux_info/meta_info.json" ]; then
    # Extract counts
    unique_sum=$(awk 'NR>1 {sum+=$1} END {print sum}' "$dir/aux_info/ambig_info.tsv")
    ambig_sum=$(awk 'NR>1 {sum+=$2} END {print sum}' "$dir/aux_info/ambig_info.tsv")
    total_mapped=$(( unique_sum + ambig_sum ))
    
    # Get num_mapped from meta_info.json
    total_mapped_reads=$(jq -r '.num_mapped // 0' "$dir/aux_info/meta_info.json")
    total_mapped_reads=$(echo "$total_mapped_reads" | grep -Eo '^[0-9]+(\.[0-9]+)?$' || echo "0.00")
    
    # Get percent_mapped from meta_info.json
    percent_mapped=$(jq -r '.percent_mapped // 0' "$dir/aux_info/meta_info.json")
    percent_mapped=$(echo "$percent_mapped" | grep -Eo '^[0-9]+(\.[0-9]+)?$' || echo "0.00")

    # Get num_processed from meta_info.json
    total_reads=$(jq -r '.num_processed // 0' "$dir/aux_info/meta_info.json")
    total_reads=$(echo "$total_reads" | grep -Eo '^[0-9]+(\.[0-9]+)?$' || echo "0.00")
    
    # Calculate percentages (of mapped reads)
    if [ "$total_mapped" -gt 0 ]; then
      unique_pct=$(echo "scale=2; 100*$unique_sum/$total_mapped" | bc)
      ambig_pct=$(echo "scale=2; 100*$ambig_sum/$total_mapped" | bc)
    else
      unique_pct="0.00"
      ambig_pct="0.00"
    fi

    # Calculate counts; use scale=0 to round to integer
    total_uniquely_mapped=$(echo "$total_mapped_reads * $unique_pct / 100" | bc | awk '{printf "%d", $1}')
    total_multi_mapped=$(echo "$total_mapped_reads * $ambig_pct / 100" | bc | awk '{printf "%d", $1}')
    
    echo -e "$dir\t$unique_pct\t$ambig_pct\t$total_mapped_reads\t$total_uniquely_mapped\t$total_multi_mapped\t$percent_mapped\t$total_reads" >> "$temp_file"
  else
    echo "Warning: Missing required files for $dir" >&2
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
    if ($2 < min_unique) min_unique=$2;
    if ($2 > max_unique) max_unique=$2;
    if ($3 < min_multi) min_multi=$3;
    if ($3 > max_multi) max_multi=$3;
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