import Foundation
import PDFKit
for path in CommandLine.arguments.dropFirst() {
    guard let pdf = PDFDocument(url: URL(fileURLWithPath: path)) else { fatalError(path) }
    for i in 0 ..< pdf.pageCount {
        print("PAGE \(i + 1)")
        print(pdf.page(at: i)?.string ?? "")
    }
}
