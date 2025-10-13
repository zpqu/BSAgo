// Package vcf util contains helper functions for processing genotype fields.
package vcf

import (
    "strconv"
    "strings"
)

// GetDepths extracts total read depth (REF + ALT) for each genotype field.
//
// Args:
//  genos: slice of genotype strings (one per sample).
//
// Returns:
//  A slice of integers representing total depths.
func GetDepths(genos []string) []int {
    dps := make([]int, len(genos))
    for i, geno := range genos {
        if geno == "." {
            continue
        }
        parts := strings.Split(geno, ":")
        if len(parts) < 3 {
            continue
        }
        ad := parts[2]
        dpParts := strings.Split(ad, ",")
        if len(dpParts) < 2 {
            continue
        }
        ref, err1 := strconv.Atoi(dpParts[0])
        alt, err2 := strconv.Atoi(dpParts[1])
        if err1 == nil && err2 == nil {
            dps[i] = ref + alt
        }
    }
    return dps
}

// UpdateGenotypes rewrites genotype fields to reflect only the selected ALT allele.
//
// Args: 
//  genos: slice of genotype strings.
//  altIdx: index of the selected alternate allele (0-based).
//
// Returns:
//  A new slice of genotype strings with updated allele data.
func UpdateGenotypes(genos []string, altIdx int) []string {
    result := make([]string, len(genos))
    for i, geno := range genos {
        if geno == "." {
            result[i] = "."
            continue
        }
        parts := strings.Split(geno, ":")
        newParts := append([]string(nil), parts...)

        // Update AD (allelic depths)
        if len(parts) > 2 {
            adParts := strings.Split(parts[2], ",")
            if len(adParts) > altIdx+1 {
                newParts[2] = adParts[0] + "," + adParts[altIdx+1]
            }
        }

        // Update AO (alternate observations)
        if len(parts) > 5 {
            aoParts := strings.Split(parts[5], ",")
            if len(aoParts) > altIdx {
                newParts[5] = aoParts[altIdx]
            }
        }

        // Infer genotype (GT)
        refAlt := strings.Split(newParts[2], ",")
        if len(refAlt) != 2 {
            result[i] = strings.Join(newParts, ":")
            continue
        }
        ref, _ := strconv.Atoi(refAlt[0])
        alt, _ := strconv.Atoi(refAlt[1])

        switch {
        case ref > 0 && alt > 0:
            newParts[0] = "0/1"
        case alt >0:
            newParts[0] = "1/1"
        default:
            newParts[0] = "0/0"
        }
        result[i] = strings.Join(newParts, ":")
    }
    return result
}

// UpdateInfoField selects the appropriate value for multi-allelic INFO fields.
//
// Args:
//  info: INFO string from a VCF record (semicolon-separated key=value pairs).
//  altIdx: index of the selected alternate allele.
//
// Returns:
//  The undated INFO string.
func UpdateInfoField(info string, altIdx int) string {
    if info == "." {
        return info
    }
    parts := strings.Split(info, ";")
    newParts := make([]string, 0, len(parts))

    for _, part := range parts {
        sub := strings.SplitN(part, "=", 2)
        if len(sub) != 2 {
            newParts = append(newParts, part)
            continue
        }
        key, val := sub[0], sub[1]
        values := strings.Split(val, ",")
        if len(values) == 1 || altIdx >= len(values) {
            newParts = append(newParts, part)
            continue
        }
        newParts = append(newParts, key+"="+values[altIdx])
    }
    return strings.Join(newParts, ";")
}

