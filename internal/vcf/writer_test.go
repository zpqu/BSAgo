// Unit tests for the VCF reader.
package vcf

import (
    "bufio"
    "bytes"
    "compress/gzip"
    "os"
    "path/filepath"
    "strings"
    "testing"
)

// Defines simple header and data lines for testing.
var (
    testHeaders = []string{
        "##fileformat=VCFv4.2",
        "##source=test",
    }
    testTitle = []string{
        "#CHROM", "POS", "ID", "REF", "ALT", 
        "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE1",
    }
    testRecords = [][]string{
        {"chr1", "100", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"},
        {"chr1", "200", ".", "T", "C", "99", "PASS", ".", "GT", "1/1"},
    }
)

// readFileContent reads back the content from a file or gzipped file.
func readFileContent(path string) (string, error) {
    f, err := os.Open(path)
    if err != nil {
        return "", err
    }
    defer f.Close()

    var reader *bufio.Reader
    if strings.HasSuffix(path, ".gz") {
        gzr, err := gzip.NewReader(f)
        if err != nil {
            return "", err
        }
        defer gzr.Close()
        reader = bufio.NewReader(gzr)
    } else {
        reader = bufio.NewReader(f)
    }

    var buf bytes.Buffer
    for {
        line, err := reader.ReadString('\n')
        buf.WriteString(line)
        if err != nil {
            break
        }
    }
    return buf.String(), nil
}

// TestWriter_CreateAndWrite tests writing to both plain and gzip-compressed files.
func TestWriter_CreateAndWrite(t *testing.T) {
    tests := []struct {
        name string
        compressed bool
    }{
        {"PlainVCF", false},
        {"GzipVCV", true},
    }

    for _, tt := range tests {
        t.Run(tt.name, func(t *testing.T) {
            // Create tmp file
            tmpDir := t.TempDir()
            ext := ".vcf"
            if tt.compressed {
                ext = "vcf.gz"
            }
            path := filepath.Join(tmpDir, "test"+ext)

            // Create writer
            w, err := Create(path)
            if err != nil {
                t.Fatalf("Create: %v", err)
            }

            // Write header and records
            if err := w.WriteHeader(testHeaders, testTitle); err != nil {
                t.Fatalf("WriteHeader: %v", err)
            }
            for _, record := range testRecords {
                if err := w.WriteRecord(record); err != nil {
                    t.Fatalf("WriteRecord: %v", err)
                }
            }

            // Close writer
            if err := w.Close(); err != nil {
                t.Fatalf("Close: %v", err)
            }

            // Verify file exists and content
            content, err := readFileContent(path)
            if err != nil {
                t.Fatalf("readFileContent: %v", err)
            }

            for _, header := range testHeaders {
                if !strings.Contains(content, header) {
                    t.Errorf("missing header: %s", header)
                }
            }
            if !strings.Contains(content, "#CHROM\tPOS\tID") {
                t.Errorf("missing title line")
            }
            if !strings.Contains(content, "chr1\t100") || 
                !strings.Contains(content, "chr1\t200") {
                t.Errorf("missing record lines")
            }
        })
    }
}

