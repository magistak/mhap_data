// 1. go to page with table from http://bioinformatics.sibcb.ac.cn/
// 2. change from displaying 10 rows to 100 rows
// 3. change 59 pages in script to actual number of pages in table.

async function scrapeReactTable() {
    console.log('Starting table scrape...');
    let allData = [];
    
    // Get headers
    const headers = Array.from(document.querySelectorAll('.rt-thead .rt-th')).map(th => th.textContent.trim());
    allData.push(headers);
    
    // Use known page count
    const totalPages = 59;
    
    for (let page = 1; page <= totalPages; page++) {
        console.log(`Scraping page ${page}/${totalPages}...`);
        
        // Get current page data
        const pageData = Array.from(document.querySelectorAll('.rt-tr-group .rt-tr')).map(row => 
            Array.from(row.querySelectorAll('.rt-td')).map(cell => cell.textContent.trim())
        );
        allData.push(...pageData);
        
        // Go to next page if not last
        if (page < totalPages) {
            const nextBtn = Array.from(document.querySelectorAll('button')).find(btn => btn.textContent.trim() === 'Next');
            if (nextBtn) {
                nextBtn.click();
                await new Promise(resolve => setTimeout(resolve, 3000)); // Increased wait time
            }
        }
    }
    
    // Convert to CSV and download
    const csvContent = allData.map(row => 
        row.map(cell => `"${cell.replace(/"/g, '""')}"`).join(',')
    ).join('\n');
    
    const blob = new Blob([csvContent], { type: 'text/csv' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = 'scraped_table.csv';
    a.click();
    
    console.log(`Downloaded CSV with ${allData.length} rows`);
}

// Run it
scrapeReactTable();