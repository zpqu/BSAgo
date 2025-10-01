// Unit tests for the VCF reader.
package vcf

import (
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"strings"
	"testing"
)

const testVCF = `##fileformat=VCFv4.2
##source=FreeBayes
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	parent_a	parent_b	bulk_wt	bulk_mt
chr1	100	.	A	T	30	PASS	AF=0.5	GT:DP	0/1:30,20	1/1:0,15	0/0:25,0	0/1:20,18
chr1	200	.	C	T,G	40	PASS	AF=0.2,0.8	GT:DP:AO	0/1:40,30,10:30,10	1/2:0,5,35:5,35	0/0:50,0,0:0,0	1/1:10,0,40:0,40
chr2	300	.	G	A	50	LOW_COV	AF=0.1	GT:DP	0/0:100	./.:.,.	0/1:40,30	1/1:0,50
`

// setupTestFile creates a temporary VCF file and returns its path 
// and a cleanup function. If 'compressed' is true, saves as .vcf.gz.
//
// Usage in tests:
//  path, cleanup, err := setupTestFile(content, true)
//  if err != nil { t.Fatal(err) }
//  defer cleanup()
func setupTestFile(content string, compressed bool) (string, func(), error) {
    // Pick suffix based on compression
    pattern := "test-*.vcf"
    if compressed {
        pattern = "test-*.vcf.gz"
    }

	f, err := os.CreateTemp("", pattern)
	if err != nil {
		return "", func() {}, err
	}

	var writer io.WriteCloser = f
	if compressed {
		writer = gzip.NewWriter(f)
	}

    // Write content
	_, err = writer.Write([]byte(content))
	if err != nil {
        writer.Close()
		os.Remove(f.Name())
		return "", func() {}, err
	}

    // Close writer (also closes f if compressed)
    if err := writer.Close(); err != nil {
        os.Remove(f.Name())
        return "", func() {}, err
    }

    // Cleanup function: remove file when test is done
    cleanup := func() {
        os.Remove(f.Name())
    }

	return f.Name(), cleanup, nil
}

// TestOpen_ReadHeader tests reading header and title line.
func TestOpen_ReadHeader(t *testing.T) {
	path, cleanup, err := setupTestFile(testVCF, false)
	if err != nil {
		t.Fatalf("setup test file: %v", err)
	}
	defer cleanup()

	reader, err := Open(path)
	if err != nil {
		t.Fatalf("Open: %v", err)
	}
	defer reader.Close()

	headers, title, err := reader.ReadHeader()
	if err != nil {
		t.Fatalf("ReadHeader: %v", err)
	}

	if len(headers) != 3 {
		t.Errorf("expected 3 header lines, got %d", len(headers))
	}
	if headers[0] != "##fileformat=VCFv4.2" {
		t.Errorf("missing fileformat header")
	}
	if headers[1] != "##source=FreeBayes" {
		t.Error("missing source header")
	}

	if len(title) < 9 {
		t.Error("missing fields in title line")
	}
	if title[0] != "#CHROM" {
		t.Error("title[0] should be #CHROM")
	}
	if title[9] != "parent_a" {
		t.Error("sample name not parsed correctly")
	}
}

// TestOpen_GzippedFile tests opening a .vcf.gz file.
func TestOpen_GzippedFile(t *testing.T) {
    path, cleanup, err := setupTestFile(testVCF, true)
    if err != nil {
        t.Fatalf("setup gzipped test file: %v", err)
    }
    defer cleanup()

    reader, err := Open(path)
    if err != nil {
        t.Fatalf("Open .gz file: %v", err)
    }
    defer reader.Close()

    headers, title, err := reader.ReadHeader()
    if err != nil {
        t.Fatalf("ReadHeader from .gz: %v", err)
    }

    if len(headers) == 0 {
        t.Error("failed to read headers from gzipped file")
    }
    if len(title) == 0 {
        t.Error("failed to read title from gzipped file")
    }
}

// TestReader_Each tests iterating over variant lines.
func TestReader_Each(t *testing.T) {
    path, cleanup, err := setupTestFile(testVCF, false)
    if err != nil {
        t.Fatalf("setup test file: %v", err)
    }
    defer cleanup()

    reader, err := Open(path)
    if err != nil {
        t.Fatalf("Open vcf file: %v", err)
    }
    defer reader.Close()

    _, _, err = reader.ReadHeader()
    if err != nil {
        t.Fatalf("ReadHeader: %v", err)
    }

    count := 0
    err = reader.Each(func(fields []string) error {
        count++
        if len(fields) < 9 {
            return fmt.Errorf("line has fewer than 9 fields: %v", fields)
        }
        if count == 1 && fields[1] != "100" {
            return fmt.Errorf("expected POS=100, got %s", fields[1])
        }
        if count == 2 && fields[4] != "T,G" {
            return fmt.Errorf("expected ALT=T,G, got %s", fields[4])
        }
        return nil
    })
    if err != nil {
        t.Errorf("Each returned error: %v", err)
    }
    if count != 3 {
        t.Errorf("expected 3 variants, got %d", count)
    }
}

// TestReader_EachWithError tests that Each stops early on error.
func TestReader_EachWithError(t *testing.T) {
    path, cleanup, err := setupTestFile(testVCF, false)
    if err != nil {
        t.Fatalf("setup test file: %v", err)
    }
    defer cleanup()

    reader, err := Open(path)
    if err != nil {
        t.Fatalf("Open: %v", err)
    }
    defer reader.Close()

    _, _, err = reader.ReadHeader()
    if err != nil {
        t.Fatalf("ReadHeader: %v", err)
    }

    count := 0
    expectedErr := fmt.Errorf("intentional error")
    err = reader.Each(func(fields []string) error {
        count++
        if count >= 2 {
            return expectedErr
        }
        return nil
    })

    if !strings.Contains(err.Error(), expectedErr.Error()) {
        t.Errorf("expected error %v, got %v", expectedErr, err)
    }
    if count != 2 {
        t.Errorf("expected to stop at 2, but ran %d times", count)
    }
}

// TestReader_MissingChromLine tests behavior when #CHROM is missing
func TestReader_MissingChromLine(t *testing.T) {
    content := `##fileformat=VCFv4.2
##INFO=<ID=AF>
`

    path, cleanup, err := setupTestFile(content, false)
    if err != nil {
        t.Fatalf("setup test file: %v", err)
    }
    defer cleanup()

    reader, err := Open(path)
    if err != nil {
        t.Fatalf("Open: %v", err)
    }

    _, _, err = reader.ReadHeader()
    if err == nil {
        t.Error("Expected error for missing #CHROM line")
    } else if !strings.Contains(err.Error(), "missing #CHROM line") {
        t.Errorf("unexpected error message: %v", err)
    }
}

// TestReader_EmptyFile tests opening an empty file.
func TestReader_EmptyFile(t *testing.T) {
    path, cleanup, err := setupTestFile("", false)
    if err != nil {
        t.Fatalf("setup empty file: %v", err)
    }
    defer cleanup()

    reader, err := Open(path)
    if err != nil {
        t.Fatalf("Open: %v", err)
    }

    _, _, err = reader.ReadHeader()
    if err == nil {
        t.Error("expected error for empty file")
    }
}

