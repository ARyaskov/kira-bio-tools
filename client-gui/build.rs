fn main() -> Result<(), Box<dyn std::error::Error>> {
    slint_build::compile_with_config(
        "ui/client.slint",
        slint_build::CompilerConfiguration::new().with_style("fluent".into()),
    )?;
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        winresource::WindowsResource::new()
            .set_icon("assets/solid.ico")
            .set("ProductName", "kira-bt distributed client")
            .set("FileDescription", "kira-bt distributed client")
            .compile()?;
    }
    Ok(())
}
