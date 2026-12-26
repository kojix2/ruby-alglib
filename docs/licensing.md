# Licensing

- ruby-alglib itself (the code in this repository) is distributed under the **MIT** license.
- However, [ALGLIB for C++ Free Edition](https://www.alglib.net/download.php) is under the **GPL 2+** license.
- [The alglib4 gem](https://rubygems.org/gems/alglib4) distributed with the RubyGem server is **GPL 2+** licensed because it contains ALGLIB for C++ Free Edition code.
- Please read [FAQ](https://www.alglib.net/faq.php) carefully before you use ALGLIB to understand what is allowed in the free version.
  - [Can I use ALGLIB Free Edition in a commercial application which runs on server?](https://www.alglib.net/faq.php#6bca163136cda10b16de68704cbea625)
    > You can, but there is at least one reason to buy commercial license. Everything is OK while it is just running on your server. But any action connected with distribution - selling, sublicensing, transferring to someone under nondisclosure agreement - will trigger copyleft clause. So it is safer and more convenient to buy commercial license.
- Theoretically, ruby-alglib should work with the commercial version. That is why it is MIT. But we have not verified this.

## Commercial Edition

To build with the Commercial Edition, place its C++ sources in the versioned `vendor/alglib/4.08.0/src` directory.
